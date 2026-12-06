// Copyright 2022 The Manifold Authors.
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//      http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

// '?url' is vite convention to reference a static asset.
// vite will package the asset and provide a proper URL.
import '@google/model-viewer';
import 'monaco-editor/esm/vs/editor/browser/widget/codeEditor/editor.css';
import 'monaco-editor/esm/vs/editor/standalone/browser/standalone-tokens.css';

import esbuildWasmUrl from 'esbuild-wasm/esbuild.wasm?url';
import ManifoldWorker from 'manifold-3d/lib/worker.bundled.js?worker';
import manifoldWasmUrl from 'manifold-3d/manifold.wasm?url';
import {Box3, BufferGeometry, CanvasTexture, Float32BufferAttribute, Group, LineBasicMaterial, LineSegments, Mesh, MeshBasicMaterial, PlaneGeometry, SkinnedMesh,} from 'three';

const CODE_START = '<code>';
// Loaded globally by examples.js
const exampleFunctions = self.examples;

// Links ---------------------------------------------------------------

// A share link's hash is `v=<version>&` followed by `<name><code><script>`,
// URI-encoded. Links made before versions have no `v=`. Any other hash names
// a script.
const locationHash = window.location.hash.substring(1);
let sharedPayload = locationHash;
let fragment = '';
let linkVersion = null;
try {
  fragment = decodeURIComponent(sharedPayload);
  const versioned = /^v=([^&]*)&(.*)$/s.exec(sharedPayload);
  const versionedFragment = versioned && decodeURIComponent(versioned[2]);
  if (versionedFragment?.includes(CODE_START)) {
    [, linkVersion, sharedPayload] = versioned;
    fragment = versionedFragment;
  }
} catch {
  fragment = '';
}

// A link names a major version, or `alpha` for a prerelease. Share writes
// this page's.
const [pageCore, pagePrerelease] = __MANIFOLD_VERSION__.split('-');
const pageMajor = pageCore.split('.')[0];
const shareVersion = pagePrerelease ? 'alpha' : pageMajor;

// The editor is deployed at the site root, at alpha/ and at v<major>/, and
// older releases at vX.Y.Z/.
const siteRoot = new URL(
    /\/(alpha|v\d+(\.\d+)*(-[\w.-]+)?)\/[^/]*$/.test(window.location.pathname) ?
        '../' :
        './',
    window.location.href);
const thisDeployment = new URL('./', window.location.href).href;

// The folder that serves a version: alpha/, the site root for the newest
// major, and v<major>/ for older ones, from 3 on. A major above this page's
// goes to the site root, which knows the newest. Null if there is none.
function deploymentFor(version) {
  if (version === 'alpha') return new URL('alpha/', siteRoot).href;
  if (!/^[1-9][0-9]*$/.test(version) || Number(version) < 3) return null;
  return Number(version) < Number(pageMajor) ?
      new URL(`v${version}/`, siteRoot).href :
      siteRoot.href;
}

// A link runs here for this page's major, and for alpha on a prerelease page.
const linkMatchesPage = linkVersion === pageMajor ||
    (linkVersion === 'alpha' && pagePrerelease != null);

const poster = document.querySelector('#poster');
const linkTarget =
    linkVersion != null && !linkMatchesPage && deploymentFor(linkVersion);
// A link whose deployment is this one has nowhere to go.
const leaving = linkTarget && linkTarget !== thisDeployment;
const unknownVersion = linkVersion != null && !linkMatchesPage && !leaving;
// A link without a version was made on the deployment it names. On the site
// root that was version 3.
const bumped = linkVersion == null && fragment.includes(CODE_START) &&
    thisDeployment === siteRoot.href;
if (leaving) {
  poster.textContent = `Opening in version ${linkVersion}...`;
  window.location.replace(`${linkTarget}#v=${linkVersion}&${sharedPayload}`);
} else if (unknownVersion) {
  // The script stays in the link, unsaved and not run.
  const editorLink = document.createElement('a');
  editorLink.href = './';
  editorLink.textContent = 'Open the editor';
  poster.replaceChildren(
      `This link is for ManifoldCAD version "${
          linkVersion}", which is not available here yet. `,
      editorLink);
} else if (bumped) {
  // A link without a version opens on v3 for now, after a click, without a
  // version. Back returns here.
  const v3Url = new URL('v3/#' + sharedPayload, siteRoot).href;
  const versionedLink = document.querySelector('#bumper-link');
  const copyButton = document.querySelector('#bumper-copy');
  const openButton = document.querySelector('#bumper-open');
  versionedLink.value = new URL('#v=3&' + sharedPayload, siteRoot).href;
  copyButton.onclick = async () => {
    try {
      await navigator.clipboard.writeText(versionedLink.value);
      copyButton.textContent = 'Copied';
    } catch {
      copyButton.textContent = 'Copy failed: copy the link above';
      versionedLink.select();
    }
  };
  openButton.onclick = () => window.location.assign(v3Url);
  document.querySelector('.page').inert = true;
  document.querySelector('#bumper').hidden = false;
  copyButton.focus();
}
// Nothing else runs on a page that is leaving or not opening its link, so
// the editor's controls do nothing there.
if (leaving || unknownVersion || bumped) {
  for (const controls of document.querySelectorAll('.header, #editor')) {
    controls.inert = true;
  }
  await new Promise(() => {});
}

if (navigator.serviceWorker) {
  const params = new URLSearchParams(window.location.search);
  const disableServiceWorker = params.has('no-sw');
  const isLocalhost = window.location.hostname === 'localhost' ||
      window.location.hostname === '127.0.0.1';
  const isDevEnv = import.meta.env.DEV;

  if (window.caches) {
    window.caches.keys().then(keys => {
      // Caches are keyed by deployment scope ('manifoldCAD-cache:'), and
      // the service worker prunes its own. Anything left on the old
      // 'manifoldCAD-cache-' scheme is dead and can go.
      keys.filter(key => key.startsWith('manifoldCAD-cache-'))
          .forEach(key => window.caches.delete(key));
    });
  }

  // Disable the service worker if asked, in development, or on localhost.
  if (disableServiceWorker || isDevEnv || isLocalhost) {
    // Explicit escape hatch for debugging cache-related issues.
    navigator.serviceWorker.getRegistrations().then(registrations => {
      registrations.forEach(registration => registration.unregister());
    });
  } else {
    // Resolve against the current page URL so production asset paths don't
    // redirect registration into /assets.
    const serviceWorkerUrl =
        new URL('./service-worker.js', window.location.href);
    // The site root's worker also covers the other deployments, and serves
    // one until its own worker is installed. An older worker at the same URL
    // may also serve a page until the new one takes over. Only the worker that
    // served the page has its files cached, so the page reloads once under
    // its own worker. The marker stops a reload loop in this tab.
    const servedBy = window.manifoldcadServedBy;
    const key = 'manifoldcad-sw-controller-refresh:' + thisDeployment;
    const reloadOnce = () => {
      if (window.sessionStorage.getItem(key)) return;
      window.sessionStorage.setItem(key, '1');
      window.location.reload();
    };
    // Another scope's worker taking over, such as a newer root worker on a
    // folder's page, does not spend the reload: this folder's worker follows.
    const onControllerChange = () => {
      if (navigator.serviceWorker.controller?.scriptURL ===
          serviceWorkerUrl.href) {
        reloadOnce();
      }
    };
    let watching = true;
    const stopWatching = () => {
      watching = false;
      navigator.serviceWorker.removeEventListener(
          'controllerchange', onControllerChange);
    };
    navigator.serviceWorker.addEventListener(
        'controllerchange', onControllerChange);
    navigator.serviceWorker
        .register(serviceWorkerUrl, {scope: './', updateViaCache: 'none'})
        .then(async registration => {
          // If this load's install fails, a worker installed later from
          // another tab takes over this page without reloading it.
          // The registration may still list the failed worker as installing
          // when its state changes.
          const first = registration.installing;
          const stopIfFailed = () => {
            if (first.state === 'redundant' &&
                [null, first].includes(registration.installing) &&
                !registration.waiting && !registration.active) {
              stopWatching();
            }
          };
          first?.addEventListener('statechange', stopIfFailed);
          if (first) stopIfFailed();
          await navigator.serviceWorker.ready;
          if (!watching) return;
          if (navigator.serviceWorker.controller !== servedBy ||
              servedBy?.scriptURL !== serviceWorkerUrl.href) {
            reloadOnce();
            return;
          }
          window.sessionStorage.removeItem(key);
          // A newer worker found by this page's load may still take over from
          // the one serving it. Once none can, later updates never reload the
          // page.
          await registration.update().catch(() => {});
          const incoming = registration.installing ?? registration.waiting ??
              (registration.active !== servedBy ? registration.active : null);
          if (!incoming) {
            stopWatching();
            return;
          }
          incoming.addEventListener('statechange', () => {
            if (incoming.state === 'redundant') stopWatching();
          });
        })
        .catch(error => {
          stopWatching();
          console.error('Service worker registration failed:', error);
        });
  }
}

let editor = null;
let monaco = null;
let monacoModulesPromise = null;
let monacoSuggestPromise = null;
let monacoNavigationPromise = null;
let monacoContributionsReady = false;
let autoTypings = null;
let autoTypingsPromise = null;
let esbuildWasmPreloadPromise = null;
let updateTypeIndicator = () => {};

function memoizeAsync(loadFn, {resetOnReject = false} = {}) {
  let promise = null;
  return () => {
    if (!promise) {
      promise = Promise.resolve().then(loadFn);
      if (resetOnReject) {
        promise = promise.catch(error => {
          promise = null;
          throw error;
        });
      }
    }
    return promise;
  };
}

const loadMonacoModules = memoizeAsync(async () => {
  monacoModulesPromise =
      Promise
          .all([
            import('monaco-editor/esm/vs/editor/editor.api'),
            // Load TS tokenizer early so first paint has syntax colors
            // without waiting for hover-driven language-service activation.
            import(
                'monaco-editor/esm/vs/basic-languages/typescript/typescript.contribution'),
            import(
                'monaco-editor/esm/vs/language/typescript/monaco.contribution'),
            // '?worker' is vite convention to load a module as a web worker.
            import('monaco-editor/esm/vs/editor/editor.worker?worker'),
            import('monaco-editor/esm/vs/language/typescript/ts.worker?worker'),
          ])
          .then(
              ([monacoModule, _, __, editorWorkerModule, tsWorkerModule]) => ({
                monaco: monacoModule,
                editorWorker: editorWorkerModule.default,
                tsWorker: tsWorkerModule.default,
              }));
  return monacoModulesPromise;
}, {resetOnReject: true});

const ensureMonacoContributionsLoaded = memoizeAsync(
    () => import('monaco-editor/esm/vs/editor/editor.all').then(module => {
      monacoContributionsReady = true;
      return module;
    }),
    {resetOnReject: true});

function ensureMonacoSuggestLoaded() {
  // Load only the minimal contributions needed for autocomplete/parameter
  // hints. These need to be loaded before editor creation to attach reliably.
  monacoSuggestPromise =
      monacoSuggestPromise ?? ensureMonacoSuggestLoadedMemoized();
  return monacoSuggestPromise;
}

const ensureMonacoSuggestLoadedMemoized = memoizeAsync(
    () => Promise.all([
      import(
          'monaco-editor/esm/vs/editor/contrib/suggest/browser/suggestController.js'),
      import(
          'monaco-editor/esm/vs/editor/contrib/parameterHints/browser/parameterHints.js'),
    ]),
    {resetOnReject: true});

function ensureMonacoNavigationLoaded() {
  // Minimal contributions that enable clickable links + hover + "go to
  // definition" without pulling the full `editor.all` bundle up-front.
  monacoNavigationPromise =
      monacoNavigationPromise ?? ensureMonacoNavigationLoadedMemoized();
  return monacoNavigationPromise;
}

const ensureMonacoNavigationLoadedMemoized = memoizeAsync(
    () => Promise.all([
      import('monaco-editor/esm/vs/editor/contrib/links/browser/links.js'),
      import(
          'monaco-editor/esm/vs/editor/contrib/hover/browser/hoverContribution.js'),
      import(
          'monaco-editor/esm/vs/editor/contrib/gotoSymbol/browser/goToCommands.js'),
    ]),
    {resetOnReject: true});

const ensureEsbuildWasmPreloaded = memoizeAsync(
    () => fetch(esbuildWasmUrl, {cache: 'force-cache'}).then(response => {
      if (!response.ok) {
        throw new Error(`Failed to preload esbuild.wasm (${response.status})`);
      }
      return response.arrayBuffer();
    }),
    {resetOnReject: true});

// Pane resizing - draggable pane dividers ---------------------

const LEFT_PANE_MIN_PERCENT = 20;
const LEFT_PANE_MAX_PERCENT = 80;
const VIEWER_PANE_MIN_PERCENT = 35;
const VIEWER_PANE_MAX_PERCENT = 90;

// Keep percentages within practical bounds so panes stay usable.
function clampToRange(value, minValue, maxValue) {
  return Math.min(maxValue, Math.max(minValue, value));
}

// Attach pointer-drag behavior to a splitter element.
// The callback receives pointer-move events and applies the layout update.
function attachSplitterDrag(splitterElement, handleDragMove) {
  if (!splitterElement) return;

  splitterElement.addEventListener('pointerdown', pointerDownEvent => {
    const isMobileLayout = window.matchMedia('(max-width: 820px)').matches;
    if (isMobileLayout) return;

    pointerDownEvent.preventDefault();
    splitterElement.setPointerCapture(pointerDownEvent.pointerId);

    const onPointerMove = moveEvent => handleDragMove(moveEvent);
    const onPointerEnd = endEvent => {
      splitterElement.releasePointerCapture(endEvent.pointerId);
      splitterElement.removeEventListener('pointermove', onPointerMove);
      splitterElement.removeEventListener('pointerup', onPointerEnd);
      splitterElement.removeEventListener('pointercancel', onPointerEnd);
    };

    splitterElement.addEventListener('pointermove', onPointerMove);
    splitterElement.addEventListener('pointerup', onPointerEnd);
    splitterElement.addEventListener('pointercancel', onPointerEnd);
  });
}

function setupPaneSplitters() {
  const pageElement = document.querySelector('.page');
  const workbenchElement = document.getElementById('workbench');
  const rightPaneElement = document.getElementById('rightPane');
  const horizontalSplitterElement = document.getElementById('split-x');
  const verticalSplitterElement = document.getElementById('split-y');
  const leftPaneStorageKey = 'leftPanePercent';
  const viewerPaneStorageKey = 'viewerPanePercent';

  if (!pageElement || !workbenchElement || !rightPaneElement) return;

  // Restore saved pane percentages on refresh when they are valid numbers.
  const savedLeftPane = Number(window.localStorage.getItem(leftPaneStorageKey));
  if (Number.isFinite(savedLeftPane)) {
    const clampedLeftPanePercent = clampToRange(
        savedLeftPane, LEFT_PANE_MIN_PERCENT, LEFT_PANE_MAX_PERCENT);
    pageElement.style.setProperty('--left-pane', `${clampedLeftPanePercent}%`);
  }

  const savedViewerPane =
      Number(window.localStorage.getItem(viewerPaneStorageKey));
  if (Number.isFinite(savedViewerPane)) {
    const clampedViewerPanePercent = clampToRange(
        savedViewerPane, VIEWER_PANE_MIN_PERCENT, VIEWER_PANE_MAX_PERCENT);
    pageElement.style.setProperty(
        '--viewer-pane', `${clampedViewerPanePercent}%`);
  }

  attachSplitterDrag(horizontalSplitterElement, moveEvent => {
    // Convert pointer X position to a percentage of the full workbench width.
    const workbenchBounds = workbenchElement.getBoundingClientRect();
    const leftPanePercent =
        ((moveEvent.clientX - workbenchBounds.left) / workbenchBounds.width) *
        100;
    const clampedLeftPanePercent = clampToRange(
        leftPanePercent, LEFT_PANE_MIN_PERCENT, LEFT_PANE_MAX_PERCENT);
    pageElement.style.setProperty('--left-pane', `${clampedLeftPanePercent}%`);
    window.localStorage.setItem(leftPaneStorageKey, clampedLeftPanePercent);

    // Monaco reacts to container size changes, but an explicit layout keeps
    // drag updates immediate and smooth.
    editor?.layout({});
  });

  attachSplitterDrag(verticalSplitterElement, moveEvent => {
    // Convert pointer Y position to a percentage of the right pane height.
    const rightPaneBounds = rightPaneElement.getBoundingClientRect();
    const viewerPanePercent =
        ((moveEvent.clientY - rightPaneBounds.top) / rightPaneBounds.height) *
        100;
    const clampedViewerPanePercent = clampToRange(
        viewerPanePercent, VIEWER_PANE_MIN_PERCENT, VIEWER_PANE_MAX_PERCENT);
    pageElement.style.setProperty(
        '--viewer-pane', `${clampedViewerPanePercent}%`);
    window.localStorage.setItem(viewerPaneStorageKey, clampedViewerPanePercent);
  });
}

setupPaneSplitters();

// Edit UI ------------------------------------------------------------

const undoButton = document.querySelector('#undo');
const redoButton = document.querySelector('#redo');
const formatButton = document.querySelector('#format');
const shareButton = document.querySelector('#share');

undoButton.onclick = () => editor.trigger('ignored', 'undo');
redoButton.onclick = () => editor.trigger('ignored', 'redo');
formatButton.onclick = () =>
    editor.trigger('ignored', 'editor.action.formatDocument');
const scriptPayload = () => encodeURIComponent(
    currentFileElement.textContent + CODE_START + editor.getValue());
// Links name their version only with v=, on the site root, which routes
// them to the folder that serves it.
shareButton.onclick = () => {
  navigator.clipboard.writeText(
      new URL(`#v=${shareVersion}&` + scriptPayload(), siteRoot).href);
  console.log('Shareable link copied to clipboard!');
  console.log('Consider shortening this URL using tinyURL.com');
};

// The version picker opens the current script in another version. It lists
// majors from 3 up to the site root's, which is the newest, and alpha.
const versionPicker = document.querySelector('#version');
const versionLabel = version => version === 'alpha' ? version : `v${version}`;
versionPicker.add(new Option(versionLabel(shareVersion), shareVersion));
fetch(new URL('version.json', siteRoot))
    .then(response => response.json())
    .then(({version}) => parseInt(version))
    .catch(() => NaN)
    .then(rootMajor => {
      // Without the root's version, list this page's major. A release page
      // always lists its own.
      const newest =
          Math.max(rootMajor || pageMajor, pagePrerelease ? 0 : pageMajor);
      const versions = [];
      for (let major = 3; major <= newest; ++major) {
        versions.push(String(major));
      }
      versions.push('alpha');
      versionPicker.replaceChildren(...versions.map(
          version => new Option(
              versionLabel(version), version, false,
              version === shareVersion)));
    });
versionPicker.onchange = () => {
  const version = versionPicker.value;
  const target = deploymentFor(version);
  versionPicker.value = shareVersion;
  if (target !== thisDeployment) {
    // An unchanged example opens as that version's own example. A script is
    // saved first, so the target finds it as it is and opens it rather than
    // a copy.
    const name = currentFileElement.textContent;
    if (exampleFunctions.get(name) === editor.getValue()) {
      window.location.assign(`${target}#` + encodeURIComponent(name));
      return;
    }
    saveCurrent();
    window.location.assign(`${target}#v=${version}&` + scriptPayload());
  }
};

// File UI ------------------------------------------------------------
const fileButton = document.querySelector('#file');
const currentFileElement = document.querySelector('#current');
const currentEditElement = document.querySelector('#current-edit');
const fileArrow = document.querySelector('#file .uparrow');
const fileDropdown = document.querySelector('#fileDropdown');
const saveContainer = document.querySelector('#save');
const saveDropdown = document.querySelector('#saveDropdown');
const saveArrow = document.querySelector('#save .uparrow');

const hideDropdown = function() {
  fileDropdown.classList.remove('show');
  saveDropdown.classList.remove('show');
  fileArrow.classList.remove('down');
  saveArrow.classList.remove('down');
};
const toggleFileDropdown = function(event) {
  event.stopPropagation();
  fileDropdown.classList.toggle('show');
  fileArrow.classList.toggle('down');
};
const toggleSaveDropdown = function(event) {
  event.stopPropagation();
  saveDropdown.classList.toggle('show');
  saveArrow.classList.toggle('down');
};
fileButton.onclick = toggleFileDropdown;
saveArrow.parentElement.onclick = toggleSaveDropdown;
document.body.onclick = hideDropdown;

const prefix = 'ManifoldCAD';
function getScript(name) {
  return window.localStorage.getItem(prefix + name);
}
function setScript(name, code) {
  window.localStorage.setItem(prefix + name, code);
}
function removeScript(name) {
  window.localStorage.removeItem(prefix + name);
}
function nthKey(n) {
  if (n >= window.localStorage.length) return;
  const key = window.localStorage.key(n);
  if (key.startsWith(prefix)) {
    return key.slice(prefix.length);
  }
}

function getAllScripts() {
  const files = {};
  for (const [name, contents] of exampleFunctions) {
    files[name] = contents;
  }

  for (let i = 0; i < window.localStorage.length; i++) {
    const key = nthKey(i);
    if (!key || key === 'currentName' || key === 'safe') continue;
    files[key] = getScript(key)
  }
  return files;
}

function getModelForScript(filename) {
  if (!monaco) {
    throw new Error('Monaco is not initialized yet.');
  }
  const uri = monaco.Uri.parse(`inmemory://model/${filename}.ts`);
  const model = monaco.editor.getModel(uri) ||
      monaco.editor.createModel('', 'typescript', uri);
  model.updateOptions({tabSize: 2});
  return model;
}

function saveCurrent() {
  if (editor) {
    const currentName = currentFileElement.textContent;
    if (!exampleFunctions.get(currentName)) {
      setScript(currentName, editor.getValue());
    }
  }
};

window.onpagehide = saveCurrent;
window.beforeunload = saveCurrent;

let switching = false;
let isExample = true;
function syncCurrentEditVisibility(scriptName) {
  if (!currentEditElement) return;
  // Show current edit icon only for user scripts.
  currentEditElement.style.display =
      exampleFunctions.get(scriptName) == null ? 'inline-block' : 'none';
}

let resetCamera = true;

function switchTo(scriptName) {
  if (editor) {
    switching = true;
    currentFileElement.textContent = scriptName;
    setScript('currentName', scriptName);
    isExample = exampleFunctions.get(scriptName) != null;
    syncCurrentEditVisibility(scriptName);
    const code = isExample ? exampleFunctions.get(scriptName) :
                             getScript(scriptName) ?? '';
    window.location.hash = '#' + scriptName;
    const model = getModelForScript(scriptName);
    editor.setModel(model);
    resetCamera = true;

    // Either editor.setValue() or model.setValue() will trigger
    // onDidChangeModelContent.  This will cause some UI updates, but will also
    // get monaco-editor-auto-typings to update types.
    model.setValue(code);
  }
}

function createDropdownItem(name) {
  const container = document.createElement('div');
  container.classList.add('item');
  const button = document.createElement('button');
  container.appendChild(button);
  button.type = 'button';
  button.classList.add('blue', 'item');
  const label = document.createElement('span');
  button.appendChild(label);
  label.textContent = name;

  button.onclick = function() {
    saveCurrent();
    switchTo(label.textContent);
  };
  // Stop text input spaces from triggering the button
  button.onkeyup = function(event) {
    event.preventDefault();
  };
  return button;
}

function addIcon(button) {
  const icon = document.createElement('button');
  icon.classList.add('icon');
  button.parentElement.appendChild(icon);
  return icon;
}

function uniqueName(name) {
  let num = 1;
  let newName = name;
  // 'safe' and 'currentName' share the script storage prefix.
  while (getScript(newName) != null || exampleFunctions.get(newName) != null ||
         newName === 'safe' || newName === 'currentName') {
    newName = name + ' ' + num++;
  }
  return newName;
}

function addEdit(button) {
  const label = button.firstChild;
  const trash = addIcon(button);
  trash.classList.add('trash');
  let lastClick = 0;

  trash.onclick = function(event) {
    event.stopPropagation();
    if (button.classList.contains('blue')) {
      lastClick = performance.now();
      button.classList.remove('blue');
      button.classList.add('red');
      document.body.addEventListener('click', function() {
        button.classList.add('blue');
        button.classList.remove('red');
      }, {once: true});
    } else if (performance.now() - lastClick > 500) {
      removeScript(label.textContent);
      if (currentFileElement.textContent == label.textContent) {
        switchTo('Intro');
      }
      const container = button.parentElement;
      container.parentElement.removeChild(container);
    }
  };
}

function startRenameCurrentScript() {
  const oldName = currentFileElement.textContent;
  if (exampleFunctions.get(oldName) != null) return;

  hideDropdown();
  const code = getScript(oldName) ?? '';
  currentEditElement.style.display = 'none';
  // Rename in the same place (no extra input box).
  currentFileElement.contentEditable = 'true';
  currentFileElement.classList.add('renaming');
  currentFileElement.spellcheck = false;
  currentFileElement.focus();
  const selection = window.getSelection();
  const range = document.createRange();
  range.selectNodeContents(currentFileElement);
  selection.removeAllRanges();
  selection.addRange(range);

  function finishRename(revert = false) {
    const input = currentFileElement.textContent.trim();
    const shouldRename = !revert && input && input !== oldName;
    const newName = shouldRename ? uniqueName(input) : oldName;
    currentFileElement.contentEditable = 'false';
    currentFileElement.classList.remove('renaming');
    currentFileElement.textContent = newName;
    if (shouldRename) {
      // Keep storage key and dropdown label in sync with new name.
      setScript('currentName', newName);
      removeScript(oldName);
      setScript(newName, code);
      for (const item of fileDropdown.children) {
        const span = item.querySelector('button span');
        if (span && span.textContent === oldName) {
          span.textContent = newName;
          break;
        }
      }
    }
    syncCurrentEditVisibility(currentFileElement.textContent);
  }

  currentFileElement.onkeydown = event => {
    // Enter = save, Escape = cancel.
    if (event.key === 'Enter') {
      event.preventDefault();
      finishRename();
    } else if (event.key === 'Escape') {
      event.preventDefault();
      finishRename(true);
    }
  };
  currentFileElement.onblur = () => finishRename();
}

if (currentEditElement) {
  currentEditElement.onclick = event => {
    event.preventDefault();
    event.stopPropagation();
    startRenameCurrentScript();
  };
}

const newButton = document.querySelector('#new');
function newItem(code, scriptName = undefined) {
  const name = uniqueName(scriptName ?? 'New Script');
  setScript(name, code);
  const nextButton = createDropdownItem(name);
  newButton.insertAdjacentElement('afterend', nextButton.parentElement);
  addEdit(nextButton);
  return {button: nextButton, name};
};
newButton.onclick = function() {
  newItem('').button.click();
};

const runButton = document.querySelector('#compile');
let manifoldInitialized = false;
let autoExecute = true;

function initializeRun() {
  runButton.disabled = false;
  if (autoExecute) {
    runButton.click();
  } else {
    poster.textContent = 'Auto-run disabled';
  }
}

// Editor ------------------------------------------------------------

async function createEditor() {
  const monacoModules = await loadMonacoModules();
  monaco = monacoModules.monaco;
  const {editorWorker, tsWorker} = monacoModules;
  await ensureMonacoSuggestLoaded();
  await ensureMonacoNavigationLoaded();
  self.MonacoEnvironment = {
    getWorker: (_, label) => {
      if (label === 'typescript' || label === 'javascript') {
        return new tsWorker();
      } else {
        return new editorWorker();
      }
    }
  };

  editor = monaco.editor.create(document.getElementById('editor'), {
    language: 'typescript',
    theme: 'vs',
    automaticLayout: true,
    minimap: {enabled: false},
    quickSuggestions: true,
    suggestOnTriggerCharacters: true,
    parameterHints: {enabled: true},


    // make monaco editor to wrap the content,and hide horizontal
    // scrollbar----start----:

    // make text wrap to the next line when it exceeds the width of the editor:
    wordWrap: 'on',

    // remove horizontal scrollbar:
    scrollbar: {
      horizontal: 'hidden',
      verticalScrollbarSize: 8,
    },
    // make monaco editor to wrap the content,and hide horizontal
    // scrollbar----end-------.


  });

  monaco.languages.typescript.typescriptDefaults.setCompilerOptions({
    target: monaco.languages.typescript.ScriptTarget.ESNext,
    allowNonTsExtensions: true,
  });

  // Make sure `manifold-3d/manifoldCAD` types are available for import.
  const manifoldCADTypesUrl =
      new URL('./manifoldCAD.d.ts', window.location.href);
  const manifoldCADGlobalsTypesUrl =
      new URL('./manifoldCADGlobals.d.ts', window.location.href);

  monaco.languages.typescript.typescriptDefaults.addExtraLib(
      await (await fetch(manifoldCADTypesUrl)).text(),
      'inmemory://model/node_modules/manifold-3d/manifoldCAD.d.ts');

  // Types in the global namespace for top-level scripts.
  // This could be improved in the future.  API-Extractor intentionally doesn't
  // global variables, so another tool may be a better fit.
  monaco.languages.typescript.typescriptDefaults.addExtraLib(
      (await (await fetch(manifoldCADGlobalsTypesUrl)).text())
          .replace(/^export /gm, ''));

  // Load up all scripts so that monaco can check types of multi-file models.
  for (const [filename, content] of Object.entries(getAllScripts())) {
    getModelForScript(filename).setValue(content);
  }

  // Initialize auto typing on monaco editor.
  const typeIndicator = document.querySelector('#type-indicator');
  let typeIndicatorFrame = 0;

  updateTypeIndicator = () => {
    if (!typeIndicator || !autoTypings) return;
    typeIndicator.textContent =
        autoTypings.isResolving ? 'Fetching types...' : '';
    typeIndicatorFrame = autoTypings.isResolving ?
        requestAnimationFrame(updateTypeIndicator) :
        0;
  };

  const showTypeIndicator = () => {
    if (!typeIndicator) return;
    typeIndicator.textContent = 'Fetching types...';
    if (autoTypings && typeIndicatorFrame === 0) {
      typeIndicatorFrame = requestAnimationFrame(updateTypeIndicator);
    }
  };

  const ensureAutoTypings = () => {
    if (!autoTypingsPromise) {
      autoTypingsPromise =
          initializeAutoTypings(showTypeIndicator).catch(error => {
            autoTypingsPromise = null;
            console.error('Failed to initialize auto typings:', error);
          });
    }
    return autoTypingsPromise;
  };

  let enhancementsStarted = false;
  const startEnhancements = () => {
    if (enhancementsStarted) return;
    enhancementsStarted = true;
    // Start downloads in background; don't block editor interactivity.
    ensureEsbuildWasmPreloaded().catch(error => {
      console.warn('Failed to preload esbuild.wasm:', error);
    });
    ensureMonacoContributionsLoaded().catch(error => {
      console.error('Failed to load Monaco contributions:', error);
    });
    ensureAutoTypings();
  };
  // Start fetching enhancements ASAP (non-blocking), and also on first
  // interaction so suggestions are ready when the user begins typing.
  setTimeout(startEnhancements, 0);
  editor.onDidFocusEditorText(() => startEnhancements());
  editor.onDidType(() => startEnhancements());
  for (const [name] of exampleFunctions) {
    const button = createDropdownItem(name);
    fileDropdown.appendChild(button.parentElement);
  }

  const defaultName = currentFileElement.textContent;
  let currentName = defaultName;

  for (let i = 0; i < window.localStorage.length; i++) {
    const key = nthKey(i);
    if (!key) continue;
    if (key === 'currentName') {
      currentName = getScript(key);
    } else if (key === 'safe') {
      autoExecute = getScript(key) !== 'false';
    } else {
      const button = createDropdownItem(key);
      newButton.insertAdjacentElement('afterend', button.parentElement);
      addEdit(button);
    }
  }

  if (locationHash && !fragment) {
    console.log('Could not read the shared model from the URL.');
  }

  // Every version shares one localStorage, and their examples differ, so a
  // name may have nothing behind it here.
  const known = name => exampleFunctions.get(name) != null ||
      (name !== 'currentName' && name !== 'safe' && getScript(name) != null);
  const startName = known(currentName) ? currentName : defaultName;

  if (fragment.length > 0) {
    const codeIdx = fragment.indexOf(CODE_START);
    if (codeIdx != -1) {
      autoExecute = true;
      const name = fragment.substring(0, codeIdx);
      const code = fragment.substring(codeIdx + CODE_START.length);
      // A link to what this page shows under that name, as the version
      // picker makes, opens it rather than a copy.
      const shown =
          exampleFunctions.get(name) ?? (known(name) ? getScript(name) : null);
      switchTo(shown === code ? name : newItem(code, name).name);
    } else {
      const name = known(fragment) ? fragment : startName;
      if (name != currentName) {
        autoExecute = true;
      }
      switchTo(name);
    }
  } else {
    switchTo(startName);
  }

  editor.onDidChangeModelContent(e => {
    const activeName = currentFileElement.textContent;

    // The user switched models.
    if (switching) {
      switching = false;
      editor.setScrollTop(0);
      runButton.disabled = false;
      return;
    }

    // monaco-editor-auto-typings loaded types.  Do nothing.
    if (autoTypings?.isResolving && e.changes.isFlush) {
      return;
    }

    // The user edited an example.
    // Copy it into a new script.
    if (isExample && exampleFunctions.get(activeName) != editor.getValue()) {
      const cursor = editor.getPosition();
      newItem(editor.getValue()).button.click();
      editor.setPosition(cursor);
      runButton.disabled = false;
      return;
    }

    // And if we're here, the user made an edit.
    runButton.disabled = false;
  });

  window.onresize = () => {
    editor.layout({});
  };
};

const editorReady = createEditor();
// The picker carries the editor's script.
editorReady.then(() => {
  versionPicker.disabled = false;
});

async function initializeAutoTypings(showTypeIndicator) {
  const {AutoTypings, JsDelivrSourceResolver, LocalStorageCache} =
      await import('monaco-editor-auto-typings');
  self.window.typecache = new LocalStorageCache();

  // We inject manifold-3d typings locally above, and text-shaper publishes
  // broken declaration re-exports to non-existent source files. Avoid CDN
  // probes for those packages to keep refreshes quiet.
  // This skip list only affects Monaco auto-typing CDN lookups, not runtime
  // imports.
  const jsDelivrResolver = new JsDelivrSourceResolver();
  const skippedTypingPackages =
      new Set(['manifold-3d', 'text-shaper', '@types/require']);
  const shouldSkipTypingPackage = packageName => {
    return skippedTypingPackages.has(packageName);
  };
  const sourceResolver = {
    resolvePackageJson: async (packageName, version, subPath) => {
      if (shouldSkipTypingPackage(packageName)) return '';
      return jsDelivrResolver.resolvePackageJson(packageName, version, subPath);
    },
    resolveSourceFile: async (packageName, version, path) => {
      if (shouldSkipTypingPackage(packageName)) return '';
      return jsDelivrResolver.resolveSourceFile(packageName, version, path);
    }
  };

  autoTypings = await AutoTypings.create(editor, {
    sourceResolver,
    sourceCache: self.window.typecache,
    // Conservative limits: resolve shallow imports while avoiding deep fetch
    // fan-out that adds noise and slows editor/offline workflows.
    packageRecursionDepth: 1,
    fileRecursionDepth: 2,
    onUpdate: update => {
      if (update.type === 'ResolveNewImports') {
        showTypeIndicator();
      }
    },
    onError: e => {
      if (String(e?.message ?? e).includes('Not implemented yet')) {
        return;
      }
      console.error(e);
    }
  });
  updateTypeIndicator();
}

// Viewer additions -----------------------------------------------------
const mv = document.querySelector('model-viewer');
const scene =
    mv[Object.getOwnPropertySymbols(mv).find(x => x.description === 'scene')];

const animationContainer = document.querySelector('#animation');
let showEdges = false;

const camera = {
  orbit: null,
  target: null,
  fov: 0,
};

mv.addEventListener('before-render', async () => {
  if (resetCamera) {
    mv.fieldOfView = 'auto';
    await mv.updateComplete;
    mv.cameraOrbit = 'auto auto auto';
    mv.maxCameraOrbit = 'auto 180deg auto';
    mv.cameraTarget = 'auto auto auto';
    resetCamera = false;
  } else {
    scene.setTarget(camera.target.x, camera.target.y, camera.target.z);
    mv.cameraOrbit = camera.orbit.toString();
    mv.fieldOfView = camera.fov.toString() + 'deg';
  }
  mv.jumpCameraToGoal();
});

mv.addEventListener('load', () => {
  const hasAnimation = mv.availableAnimations.length > 0;
  animationContainer.style.display = hasAnimation ? 'flex' : 'none';
  if (hasAnimation) {
    play();
  }
  updateOrientationGrid();
  syncEdgeToggleButton();
  if (showEdges) {
    setEdgesVisible(true);
  }
});

// Animation ------------------------------------------------------------
const playButton = document.querySelector('#play');
const scrubber = document.querySelector('#scrubber');
let paused = false;

function play() {
  mv.play();
  playButton.classList.remove('play');
  playButton.classList.add('pause');
  paused = false;
  scrubber.classList.add('hide');
}

function pause() {
  mv.pause();
  playButton.classList.remove('pause');
  playButton.classList.add('play');
  paused = true;
  scrubber.max = mv.duration;
  scrubber.value = mv.currentTime;
  scrubber.classList.remove('hide');
}

playButton.onclick = function() {
  if (paused) {
    play();
  } else {
    pause();
  }
};

scrubber.oninput = function() {
  mv.currentTime = scrubber.value;
};

// Wireframe ------------------------------------------------------------
const edgeToggle = document.getElementById('edgesToggle');
const EDGE_KEY = 'edgeLines';
const EDGE_OVERLAY_FLAG = '__isEdgeOverlay';

edgeToggle.addEventListener('click', () => {
  showEdges = !showEdges;
  syncEdgeToggleButton();
  setEdgesVisible(showEdges);
});

function syncEdgeToggleButton() {
  if (showEdges) {
    edgeToggle.classList.add('green');
  } else {
    edgeToggle.classList.remove('green');
  }
}

function setEdgesVisible(visible) {
  const root = scene.model ?? scene;
  root.traverse((obj) => {
    if (obj.userData?.[ORIENTATION_GRID_FLAG]) return;
    if (obj.userData?.[EDGE_OVERLAY_FLAG]) return;

    if (obj.isMesh) {
      // Fix wireframe z-fighting.
      obj.material.polygonOffset = visible;
      obj.material.polygonOffsetFactor = 4;
      obj.material.polygonOffsetUnits = 4;

      if (visible && !obj.userData[EDGE_KEY]) {
        const material = new MeshBasicMaterial({
          color: 0x111111,
          wireframe: true,
          toneMapped: false,
        });

        let edgeLines;
        if (obj.isSkinnedMesh) {
          edgeLines = new SkinnedMesh(obj.geometry, material);
          edgeLines.bind(obj.skeleton, obj.bindMatrix);
          edgeLines.bindMatrix.copy(obj.bindMatrix);
          edgeLines.bindMatrixInverse.copy(obj.bindMatrixInverse);
        } else {
          edgeLines = new Mesh(obj.geometry, material);
          edgeLines.morphTargetInfluences = obj.morphTargetInfluences;
          edgeLines.morphTargetDictionary = obj.morphTargetDictionary;
        }

        edgeLines.userData[EDGE_OVERLAY_FLAG] = true;
        obj.add(edgeLines);
        obj.userData[EDGE_KEY] = edgeLines;
      }

      const edgeLines = obj.userData[EDGE_KEY];
      if (edgeLines) {
        edgeLines.visible = visible;
      }
    }
  });

  scene.queueRender?.();
}

// Orientation Grid --------------------------------------------------
const ORIENTATION_GRID_FLAG = '__isOrientationGrid';
const ORIENTATION_GRID_KEY = '__orientationGrid';

function ceilNiceNumber(value) {
  const positiveValue = Math.max(value, 1e-9);
  const exponent = Math.ceil(Math.log10(positiveValue));
  return 10 ** exponent;
}

function formatMetricLength(meters) {
  const trim = x => x.toFixed(0);
  const absMeters = Math.abs(meters);
  if (absMeters >= 10) {
    return `${trim(meters)} m`;
  }
  if (absMeters >= 0.1) {
    return `${trim(meters * 100)} cm`;
  }
  if (absMeters >= 0.01) {
    return `${trim(meters * 1000)} mm`;
  }
  return `${trim(meters * 1e6)} µm`;
}

function createAxisLabelMesh(text, size) {
  const canvas = document.createElement('canvas');
  const canvasSize = 128;
  canvas.width = 2 * canvasSize;
  canvas.height = canvasSize;
  const context = canvas.getContext('2d');
  if (!context) return null;

  context.clearRect(0, 0, 2 * canvasSize, canvasSize);
  context.fillStyle = 'rgba(0,0,0,0.8)';
  context.textAlign = 'center';
  context.textBaseline = 'middle';

  const lines = String(text).split('\n').filter(Boolean);
  context.font = '700 52px "Arial", sans-serif';

  const lineHeight = 60;
  const startY = (canvasSize / 2) - ((lines.length - 1) * lineHeight / 2);
  lines.forEach((line, index) => {
    context.fillText(line, canvasSize, startY + (index * lineHeight));
  });

  const texture = new CanvasTexture(canvas);
  texture.needsUpdate = true;
  const material = new MeshBasicMaterial({
    map: texture,
    transparent: true,
    side: 2,
    toneMapped: false,
    depthWrite: false,
  });
  const mesh = new Mesh(new PlaneGeometry(2 * size, size), material);
  mesh.userData[ORIENTATION_GRID_FLAG] = true;
  mesh.rotation.x = -Math.PI / 2;
  return mesh;
}

function createGridLinesGeometry(gridHalfExtent, numLines, spacing) {
  const vertices = [];
  const epsilon = spacing * 0.001;
  for (let i = 1; i <= numLines; i++) {
    const coordinate = i * spacing;
    vertices.push(
        -gridHalfExtent, 0, coordinate, gridHalfExtent, 0, coordinate);
    vertices.push(
        coordinate, 0, -gridHalfExtent, coordinate, 0, gridHalfExtent);
    vertices.push(
        -gridHalfExtent, 0, -coordinate, gridHalfExtent, 0, -coordinate);
    vertices.push(
        -coordinate, 0, -gridHalfExtent, -coordinate, 0, gridHalfExtent);
  }
  if (vertices.length === 0) return null;
  const geometry = new BufferGeometry();
  geometry.setAttribute('position', new Float32BufferAttribute(vertices, 3));
  return geometry;
}

function disposeOrientationGrid(grid) {
  if (!grid) return;

  grid.traverse(obj => {
    if (obj.geometry) {
      obj.geometry.dispose();
    }

    const material = obj.material;
    if (!material) return;

    const materials = Array.isArray(material) ? material : [material];
    for (const currentMaterial of materials) {
      const map = currentMaterial.map;
      if (map) {
        map.dispose();
      }
      currentMaterial.dispose();
    }
  });
}

function updateOrientationGrid() {
  const root = scene.model ?? scene;
  const previousGrid = root.userData[ORIENTATION_GRID_KEY];
  if (previousGrid) {
    disposeOrientationGrid(previousGrid);
    previousGrid.removeFromParent();
    delete root.userData[ORIENTATION_GRID_KEY];
  }

  const center = mv.getBoundingBoxCenter();
  const extent = mv.getDimensions();
  const maxDim = Math.max(extent.x, extent.y, extent.z);

  if (center.y - extent.y / 2 > 0) {
    mv.setAttribute('shadow-intensity', '0');
  } else {
    mv.setAttribute('shadow-intensity', '1');
  }

  const extentX = Math.max(
      Math.abs(center.x + extent.x / 2), Math.abs(center.x - extent.x / 2));
  const extentZ = Math.max(
      Math.abs(center.z + extent.z / 2), Math.abs(center.z - extent.z / 2));
  const modelHalfExtent = Math.max(extentX, extentZ);
  const paddedHalfExtent = modelHalfExtent * 1.2;
  const minorStep = ceilNiceNumber(paddedHalfExtent / 50);
  const numMinor = Math.ceil(paddedHalfExtent / minorStep);
  const gridHalfExtent = numMinor * minorStep;
  const maxGridDimension = gridHalfExtent * 2;

  const minorGeometry =
      createGridLinesGeometry(gridHalfExtent, numMinor, minorStep);
  const majorGeometry =
      createGridLinesGeometry(gridHalfExtent, numMinor / 10, 10 * minorStep);

  const grid = new Group();
  grid.userData[ORIENTATION_GRID_FLAG] = true;
  grid.renderOrder = 2;
  // Avoid shadow clash with animation
  grid.position.y = -0.0005 * maxDim;

  const gridPlane = new Mesh(
      new PlaneGeometry(maxGridDimension, maxGridDimension),
      new MeshBasicMaterial({
        color: 0,
        transparent: true,
        opacity: 0.1,
        side: 2,
        depthWrite: false,
        toneMapped: false,
      }));
  gridPlane.rotation.x = -Math.PI / 2;
  gridPlane.userData[ORIENTATION_GRID_FLAG] = true;
  gridPlane.userData.noHit = true;  // using <model-viewer>'s internals
  grid.add(gridPlane);

  if (minorGeometry) {
    const minorLines = new LineSegments(minorGeometry, new LineBasicMaterial({
                                          color: 0,
                                          transparent: true,
                                          opacity: 0.4,
                                          depthWrite: false,
                                          toneMapped: false,
                                        }));
    minorLines.userData[ORIENTATION_GRID_FLAG] = true;
    minorLines.userData.noHit = true;  // using <model-viewer>'s internals
    grid.add(minorLines);
  }

  if (majorGeometry) {
    const majorLines = new LineSegments(majorGeometry, new LineBasicMaterial({
                                          color: 0,
                                          transparent: true,
                                          opacity: 0.8,
                                          depthWrite: false,
                                          toneMapped: false,
                                        }));
    majorLines.userData[ORIENTATION_GRID_FLAG] = true;
    majorLines.userData.noHit = true;  // using <model-viewer>'s internals
    grid.add(majorLines);
  }

  const axisStripWidth = maxGridDimension * 0.005;
  const axisMaterial = new MeshBasicMaterial({
    color: 0,
    transparent: true,
    opacity: 0.85,
    side: 2,
    depthWrite: false,
    toneMapped: false,
  });

  const xAxis = new Mesh(
      new PlaneGeometry(maxGridDimension, axisStripWidth),
      axisMaterial.clone());
  xAxis.rotation.x = -Math.PI / 2;
  xAxis.userData[ORIENTATION_GRID_FLAG] = true;
  xAxis.userData.noHit = true;  // using <model-viewer>'s internals
  grid.add(xAxis);

  const yAxis = new Mesh(
      new PlaneGeometry(axisStripWidth, maxGridDimension),
      axisMaterial.clone());
  yAxis.rotation.x = -Math.PI / 2;
  yAxis.userData[ORIENTATION_GRID_FLAG] = true;
  yAxis.userData.noHit = true;  // using <model-viewer>'s internals
  grid.add(yAxis);

  const labelHeight = maxGridDimension * 0.07;
  const axisDimensionLabel = formatMetricLength(gridHalfExtent);

  const xLabel = createAxisLabelMesh(`+X\n${axisDimensionLabel}`, labelHeight);
  if (xLabel) {
    xLabel.position.set(gridHalfExtent + labelHeight, 0, 0);
    grid.add(xLabel);
  }

  const yLabel = createAxisLabelMesh(`+Y\n${axisDimensionLabel}`, labelHeight);
  if (yLabel) {
    yLabel.position.set(0, 0, -(gridHalfExtent + labelHeight / 2));
    grid.add(yLabel);
  }

  root.add(grid);
  root.userData[ORIENTATION_GRID_KEY] = grid;

  scene.queueRender?.();
}

// Execution ------------------------------------------------------------
const consoleElement = document.querySelector('#console');
const oldLog = console.log;
console.log = function(message) {
  consoleElement.textContent += message + '\r\n';
  consoleElement.scrollTop = consoleElement.scrollHeight;
  oldLog(message);
};

function clearConsole() {
  consoleElement.textContent = '';
}

function enableCancel() {
  runButton.firstChild.style.visibility = 'hidden';
  runButton.classList.add('red', 'cancel');
}

function disableCancel() {
  runButton.firstChild.style.visibility = 'visible';
  runButton.classList.remove('red', 'cancel');
}

function finishRun() {
  disableCancel();
  const log = consoleElement.textContent;
  // Remove "Running..."
  consoleElement.textContent = log.substring(log.indexOf('\n') + 1);
}

const output = {
  glbURL: null,
  threeMFURL: null
};
let manifoldWorker = null;

function createWorker() {
  manifoldWorker = new ManifoldWorker();

  manifoldWorker.onmessage = (e) => {
    const message = e.data;

    if (message?.type === 'ready') {
      // Run once the editor has loaded the starting script.
      if (!manifoldInitialized) editorReady.then(initializeRun);
      manifoldInitialized = true;

    } else if (message?.type === 'error') {
      // Clean up.
      setScript('safe', 'false');
      finishRun();

      // Show errors.  If the stack trace makes more sense, show that.
      const errorText = `${message.name}: ${message.message}`;
      if (message.stack && message.stack.startsWith(errorText)) {
        consoleElement.textContent += message.stack + '\r\n';
      } else {
        consoleElement.textContent += errorText + '\r\n';
      }
      consoleElement.scrollTop = consoleElement.scrollHeight;
      mv.showPoster();
      poster.textContent = 'Error';

      // Clear models.
      if (output.glbURL) URL.revokeObjectURL(output.glbURL);
      if (output.threeMFURL) URL.revokeObjectURL(output.threeMFURL);
      output.glbURL = null;
      output.threeMFURL = null;
      threemfButton.disabled = true;

      // Start all over again.  Stop the old worker first, or it stays alive
      // with its wasm memory after every error.
      manifoldWorker.terminate();
      createWorker();

    } else if (message?.type === 'log') {
      const logMessage = String(message.message ?? '');
      // Hide noisy per-module CDN fetch traces, keep other worker logs.
      if (!logMessage.startsWith('Fetching http')) {
        consoleElement.textContent += logMessage + '\r\n';
        consoleElement.scrollTop = consoleElement.scrollHeight;
      }

    } else if (message?.type === 'done') {
      setScript('safe', 'true');
      manifoldWorker.postMessage({type: 'export', extension: 'glb'});
      manifoldWorker.postMessage({type: 'export', extension: '3mf'});

      finishRun();
      runButton.disabled = true;

    } else if (message?.type === 'blob') {
      if (message.extension === 'glb') {
        if (output.glbURL) URL.revokeObjectURL(output.glbURL);
        output.glbURL = message.blobURL;
        // Record view to maintain on reload
        camera.orbit = mv.getCameraOrbit();
        camera.target = mv.getCameraTarget();
        camera.fov = mv.getFieldOfView();
        mv.fieldOfView = 'auto';

        mv.src = output.glbURL;
      } else if (message?.extension === '3mf') {
        if (output.threeMFURL) URL.revokeObjectURL(output.threeMFURL);
        output.threeMFURL = message.blobURL;
        threemfButton.disabled = false;
      }
    }
  };

  manifoldWorker.postMessage(
      {type: 'initialize', esbuildWasmUrl, manifoldWasmUrl});
}

createWorker();

async function run() {
  saveCurrent();
  setScript('safe', 'false');
  enableCancel();
  clearConsole();
  console.log('Running...');
  const files = {};
  for (const [filename, contents] of Object.entries(getAllScripts())) {
    files[`./${filename}`] = contents;
  }
  const filename = currentFileElement.textContent;
  const code = editor.getValue();
  manifoldWorker.postMessage({
    type: 'evaluate',
    code,
    filename,
    files,
    jsCDN: 'jsDelivr',
    baseUrl: window.location.href
  });
}

function cancel() {
  manifoldWorker.terminate();
  createWorker();
  finishRun();
  console.log('Run canceled');
}

runButton.onclick = function() {
  if (runButton.classList.contains('cancel')) {
    cancel();
  } else {
    run();
  }
};

function clickSave(saveButton, extension, outputName) {
  const container = saveButton.parentElement;
  return () => {
    const oldSave = saveContainer.firstElementChild;
    if (oldSave !== container) {
      saveDropdown.insertBefore(oldSave, saveDropdown.firstElementChild);
      saveContainer.insertBefore(container, saveDropdown);
      container.appendChild(saveArrow.parentElement);
    }
    const link = document.createElement('a');

    link.download =
        `${currentFileElement.textContent.trim() || 'manifold'}.${extension}`;

    link.href = output[outputName];
    link.click();
  };
}

const glbButton = document.querySelector('#glb');
glbButton.onclick = clickSave(glbButton, 'glb', 'glbURL');

const threemfButton = document.querySelector('#threemf');
threemfButton.onclick = clickSave(threemfButton, '3mf', 'threeMFURL');