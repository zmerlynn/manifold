// Browser regression test for the editor's versioned links, its version
// picker and its service worker's stalled-network fallback. The build is
// served as alpha/ and as the root of a site one folder deep, like the
// deployments on a fork's preview.
import {existsSync} from 'node:fs';
import {readFile, stat} from 'node:fs/promises';
import {createServer} from 'node:http';
import {extname, relative, resolve} from 'node:path';
import puppeteer from 'puppeteer-core';

const host = 'manifoldcad.test';
const siteRoot = '/manifold/';
const prefix = siteRoot + 'alpha/';
const dist = resolve('dist');
const chrome = process.env.CHROME_BIN ?? '/usr/bin/google-chrome';
// Shared, so its name and source carry characters the link must escape, and
// its name starts like a version.
const sharedName = 'v=3&x = 50% &';
const scripts = {
  good: `import {Manifold} from 'manifold-cad/manifoldCAD';
export default Manifold.cube(2);
`,
  [sharedName]: `import {Manifold} from 'manifold-cad/manifoldCAD';
// 10 % 3 & a=b #c
export default Manifold.cube(2);
`,
  bad: `import {Manifold} from 'manifold-cad/manifoldCAD';
throw new Error('deliberate model error');
export default Manifold.cube(1);
`,
  'open=foo': `import {Manifold} from 'manifold-cad/manifoldCAD';
export default Manifold.cube(3);
`,
  'v=3&foo': `import {Manifold} from 'manifold-cad/manifoldCAD';
export default Manifold.cube(4);
`,
};
// Share names the major version, or alpha on a prerelease.
const {version} =
    JSON.parse(await readFile(resolve('../../package.json'), 'utf8'));
const [core, prerelease] = version.split('-');
const major = core.split('.')[0];
const ownVersion = prerelease ? 'alpha' : major;
// alpha/ opens links for alpha, also when it holds a release build, and for
// its major.
const runVersions = ['alpha', major];
const newerMajor = String(Number(major) + 1);
// Where alpha/ sends links it does not open. A newer major goes to the root.
const routes = {'3': siteRoot + 'v3/', [newerMajor]: siteRoot};
// Versions with no deployment.
const otherVersions = [`${major}.0`, '3.5', '2', ''];
// Links the tests open but this page has never seen, so opening one would
// save it.
const freshName = 'v=3&y = 50% &';
if (major === '3') {
  throw new Error(`version ${version} cannot tell v=3 links from its own`);
}

if (!existsSync(chrome)) {
  if (process.env.CI) throw new Error(`Chrome not found at ${chrome}`);
  console.log(`offline test skipped: Chrome not found at ${chrome}`);
  process.exit(0);
}

function startServer() {
  const sockets = new Set();
  let offline = false;
  // The root's version.json: the build's own, another version's, or none.
  let rootVersion = 'own';
  const server = createServer(async (request, response) => {
    if (offline) return;
    const url = new URL(request.url, 'http://unused');
    const atRoot = !url.pathname.startsWith(prefix);
    const path = url.pathname.startsWith(siteRoot) ?
        url.pathname.slice((atRoot ? siteRoot : prefix).length) :
        null;
    if (atRoot && path === 'version.json' && rootVersion !== 'own') {
      if (rootVersion) {
        response.writeHead(200, {'Content-Type': 'application/json'});
        response.end(JSON.stringify({version: rootVersion}));
      } else {
        response.writeHead(404);
        response.end('not found');
      }
      return;
    }
    if (path == null) {
      response.writeHead(404);
      response.end('not found');
      return;
    }
    const name = path || 'index.html';
    const file = resolve(dist, name);
    if (relative(dist, file).startsWith('..')) {
      response.writeHead(403);
      response.end();
      return;
    }
    try {
      const info = await stat(file);
      if (!info.isFile()) throw new Error('not a file');
      const body = await readFile(file);
      response.writeHead(200, {
        'Cache-Control': 'no-cache',
        'Content-Type':
            contentTypes[extname(file)] ?? 'application/octet-stream',
      });
      response.end(body);
    } catch {
      response.writeHead(404);
      response.end('not found');
    }
  });
  server.on('connection', socket => {
    sockets.add(socket);
    socket.on('close', () => sockets.delete(socket));
  });
  return new Promise(resolveServer => server.listen(0, '127.0.0.1', () => {
    resolveServer({
      origin: `http://${host}:${server.address().port}`,
      setOffline: value => {
        offline = value;
      },
      setRootVersion: version => {
        rootVersion = version;
      },
      stop: () => new Promise(resolveStop => {
        for (const socket of sockets) socket.destroy();
        server.close(resolveStop);
      }),
    });
  }));
}

const contentTypes = {
  '.css': 'text/css',
  '.html': 'text/html',
  '.js': 'application/javascript',
  '.json': 'application/json',
  '.wasm': 'application/wasm',
};

async function choose(page, name) {
  await page.waitForFunction(
      file => [...document.querySelectorAll('#fileDropdown button.item')].some(
          item => item.textContent.trim() === file),
      {timeout: 30000}, name);
  await page.click('#file');
  await page.evaluate(file => {
    const button =
        [...document.querySelectorAll('#fileDropdown button.item')].find(
            item => item.textContent.trim() === file);
    button.click();
  }, name);
  await page.waitForFunction(
      file => document.querySelector('#current').textContent === file, {},
      name);
}

async function run(page) {
  await page.waitForFunction(
      () => !document.querySelector('#compile').disabled, {timeout: 60000});
  const before = await page.$eval('#viewer', viewer => viewer.src);
  await page.$eval('#poster', poster => poster.textContent = '');
  await page.click('#compile');
  const result = await page.waitForFunction(previous => {
    const button = document.querySelector('#compile');
    const poster = document.querySelector('#poster').textContent.trim();
    const viewer = document.querySelector('#viewer').src;
    if (!button.classList.contains('cancel') && poster === 'Error')
      return 'error';
    if (!button.classList.contains('cancel') && viewer && viewer !== previous)
      return 'done';
    return false;
  }, {timeout: 60000, polling: 100}, before);
  return result.jsonValue();
}

async function runOnline(page) {
  let error;
  for (let attempt = 0; attempt < 2; ++attempt) {
    try {
      if (await run(page) === 'done') return;
      error = new Error('online good model did not run');
    } catch (caught) {
      error = caught;
    }
  }
  throw error;
}

// The page may leave before its first load completes, so wait on the URL.
async function open(page, url) {
  await page.goto('about:blank');
  await page.goto(url, {waitUntil: 'domcontentloaded', timeout: 30000})
      .catch(() => {});
}

async function waitForUrl(page, url) {
  for (const start = Date.now(); page.url() !== url;) {
    if (Date.now() - start > 30000) {
      throw new Error(`expected ${url}, still at ${page.url()}`);
    }
    await new Promise(resolveWait => setTimeout(resolveWait, 100));
  }
}

// The picker lists majors from 3 up to `newest`, then alpha, with this
// page's own version picked.
async function pickerShows(page, newest) {
  const expected = [];
  for (let m = 3; m <= newest; ++m) expected.push(String(m));
  expected.push('alpha');
  const shown = () => page.evaluate(
      () => [...document.querySelectorAll('#version option')].map(
          option => option.value));
  for (const start = Date.now();
       JSON.stringify(await shown()) !== JSON.stringify(expected);) {
    if (Date.now() - start > 30000) {
      throw new Error(`picker shows ${await shown()}, expected ${expected}`);
    }
    await new Promise(resolveWait => setTimeout(resolveWait, 100));
  }
  const picked = await page.$eval('#version', picker => picker.value);
  if (picked !== ownVersion) throw new Error(`picker picked ${picked}`);
}

async function stubClipboard(page) {
  await page.evaluate(() => {
    navigator.clipboard.writeText = text => {
      window.copied = text;
      return Promise.resolve();
    };
  });
}

const server = await startServer();
const browser = await puppeteer.launch({
  executablePath: chrome,
  headless: true,
  args: [
    '--no-sandbox',
    `--host-resolver-rules=MAP ${host} 127.0.0.1`,
    `--unsafely-treat-insecure-origin-as-secure=${server.origin}`,
  ],
});

try {
  // Which worker served each page: the one controlling it from the start.
  const noteServedBy = () => {
    window.servedBy = navigator.serviceWorker.controller?.scriptURL;
  };
  const page = await browser.newPage();
  await page.evaluateOnNewDocument(noteServedBy);
  await page.evaluateOnNewDocument(seed => {
    for (const [name, code] of Object.entries(seed)) {
      localStorage.setItem('ManifoldCAD' + name, code);
    }
    localStorage.setItem('ManifoldCADsafe', 'false');
  }, scripts);
  // Every build writes its version for the picker.
  if (JSON.parse(await readFile(resolve(dist, 'version.json'), 'utf8'))
          .version !== version) {
    throw new Error('version.json does not hold this build\'s version');
  }
  // Without the root's version.json, the picker lists up to this page's
  // major.
  server.setRootVersion('');
  // Each deployment's own worker serves its pages, after one reload on a
  // first visit.
  for (const deployment of [prefix, siteRoot, prefix]) {
    await page.goto(
        server.origin + deployment,
        {waitUntil: 'domcontentloaded', timeout: 30000});
    await page.waitForFunction(
        worker => window.servedBy === worker &&
            !sessionStorage.getItem(
                'manifoldcad-sw-controller-refresh:' +
                new URL('./', location.href).href),
        {timeout: 60000},
        server.origin + deployment + 'service-worker.js');
  }
  await pickerShows(page, Number(major));
  // With it, up to the root's major, and always this page's if it is a
  // release.
  server.setRootVersion('3.5.5');
  await page.reload({waitUntil: 'domcontentloaded', timeout: 30000});
  await pickerShows(page, prerelease ? 3 : Number(major));
  server.setRootVersion('own');

  const cdp = await page.createCDPSession();
  const manifest = await cdp.send('Page.getAppManifest');
  const {installabilityErrors} = await cdp.send('Page.getInstallabilityErrors');
  if (manifest.errors.length || installabilityErrors.length) {
    throw new Error(`not installable: ${
        JSON.stringify([manifest.errors, installabilityErrors])}`);
  }
  // Each deployment path installs as its own app.
  if (manifest.manifest.id !== server.origin + prefix) {
    throw new Error(`app id ${manifest.manifest.id} is not this deployment`);
  }

  await choose(page, 'good');
  await runOnline(page);

  // Share names this page's version ahead of the model.
  await choose(page, sharedName);
  await stubClipboard(page);
  await page.click('#share');
  const shared = new URL(await page.evaluate(() => window.copied));
  const sharedPrefix = `#v=${ownVersion}&`;
  const sharedPayload = shared.hash.substring(sharedPrefix.length);
  if (!shared.hash.startsWith(sharedPrefix) ||
      decodeURIComponent(sharedPayload) !==
          sharedName + '<code>' + scripts[sharedName]) {
    throw new Error(`share wrote ${shared}`);
  }

  // A script name in the hash stays put, even one that looks versioned.
  for (const name of ['Intro', 'v=3&foo']) {
    await open(page, server.origin + prefix + '#' + name);
    await page.waitForFunction(
        file => document.querySelector('#current').textContent === file, {},
        name);
    if (new URL(page.url()).pathname !== prefix ||
        await page.$eval('#bumper', bumper => !bumper.hidden)) {
      throw new Error(`script name ${name} did not open in place`);
    }
  }

  // The page Chrome opens for a web+manifoldcad: link, per the manifest.
  const handler =
      (await (await page.createCDPSession()).send('Page.getAppManifest'))
          .manifest.protocolHandlers.find(
              ({protocol}) => protocol === 'web+manifoldcad');
  const v3 = server.origin + siteRoot + 'v3/#';
  // Each form opens on alpha/, or on another deployment.
  const linkForms = {
    'share link': (hash, at = prefix) => server.origin + at + '#' + hash,
    // Chrome escapes the link like encodeURIComponent into the handler's %s.
    'web+manifoldcad: link': (hash, at = prefix) =>
        handler.url.replace(prefix, at)
            .replace('%s', encodeURIComponent('web+manifoldcad:' + hash)),
  };
  const fresh = encodeURIComponent(freshName + '<code>' + scripts[sharedName]);
  const freshCopies = () => page.evaluate(
      name => Object.keys(localStorage)
                  .filter(key => key.startsWith('ManifoldCAD' + name))
                  .length,
      freshName);
  const savedCopies = () => page.evaluate(
      name => Object.keys(localStorage)
                  .filter(key => key.startsWith('ManifoldCAD' + name))
                  .length,
      sharedName);
  const ranHere = name => page.waitForFunction(
      name => document.querySelector('#current').textContent === name &&
          document.querySelector('#viewer').src &&
          !document.querySelector('#compile').classList.contains('cancel'),
      {timeout: 60000}, name);
  for (const [form, linkTo] of Object.entries(linkForms)) {
    // A link for this version runs here. The shared script is already here,
    // so the link opens it rather than a copy.
    let copies = await savedCopies();
    for (const v of runVersions) {
      await open(page, linkTo(`v=${v}&${sharedPayload}`));
      await ranHere(sharedName);
      if (await savedCopies() !== copies) {
        throw new Error(`${form}: v=${v} copied a script it already has`);
      }
    }
    // A different script under that name runs as a copy.
    await open(
        page,
        linkTo(
            `v=${ownVersion}&` +
            encodeURIComponent(sharedName + '<code>' + scripts.good)));
    await page.waitForFunction(
        name => document.querySelector('#current')
                    .textContent.startsWith(name + ' ') &&
            document.querySelector('#viewer').src &&
            !document.querySelector('#compile').classList.contains('cancel'),
        {timeout: 60000}, sharedName);
    if (await page.evaluate(
            () => localStorage.getItem(
                'ManifoldCAD' +
                document.querySelector('#current').textContent)) !==
        scripts.good) {
      throw new Error(`${form}: a changed script did not open as a copy`);
    }
    copies = await savedCopies();

    // From here on the links carry a script this page has never seen.
    // A link for another version goes straight to its deployment with the
    // same hash, without saving the script here. The root takes a newer
    // major, and says so when it is not newer than the root either.
    for (const [v, target] of Object.entries(routes)) {
      await open(page, linkTo(`v=${v}&${fresh}`));
      await waitForUrl(page, server.origin + target + `#v=${v}&${fresh}`);
      if (target === siteRoot) {
        await page.waitForFunction(
            v => document.querySelector('#poster').textContent.includes(
                `"${v}"`),
            {timeout: 30000}, v);
      }
      if (await freshCopies() !== 0) {
        throw new Error(`${form}: a v=${v} link saved its script here`);
      }
    }

    // Offline, it waits for a connection first, and offers to try anyway.
    const offline = await page.evaluateOnNewDocument(
        () => Object.defineProperty(
            navigator, 'onLine',
            {get: () => window.backOnline === true, configurable: true}));
    const stayUrl = linkTo(`v=3&${fresh}`);
    await open(page, stayUrl);
    await page.removeScriptToEvaluateOnNewDocument(offline.identifier);
    await page.waitForSelector('#poster a', {timeout: 30000});
    await new Promise(resolveWait => setTimeout(resolveWait, 2000));
    if (page.url() !== stayUrl ||
        await page.$eval('#poster a', link => link.href) !==
            v3 + 'v=3&' + fresh) {
      throw new Error(`${form}: an offline v3 link did not wait`);
    }
    await page.evaluate(() => {
      window.backOnline = true;
      window.dispatchEvent(new Event('online'));
    });
    await waitForUrl(page, v3 + 'v=3&' + fresh);

    // On the site root, a link without a version waits on the bumper, which
    // offers the link with v=3 and opens v3/ on a click. Nothing runs
    // behind it.
    const bumpedUrl = linkTo(fresh, siteRoot);
    await open(page, bumpedUrl);
    await page.waitForSelector('#bumper:not([hidden])', {timeout: 30000});
    if (!await page.evaluate(
            () => document.querySelector('.page').inert &&
                document.activeElement.closest('#bumper'))) {
      throw new Error(`${form}: bumper does not hold the focus`);
    }
    const offered = await page.$eval('#bumper-link', input => input.value);
    if (offered !== server.origin + siteRoot + '#v=3&' + fresh) {
      throw new Error(`${form}: bumper offered ${offered}`);
    }
    await stubClipboard(page);
    await page.click('#bumper-copy');
    if (await page.evaluate(() => window.copied) !== offered) {
      throw new Error(`${form}: bumper did not copy its link`);
    }
    await new Promise(resolveWait => setTimeout(resolveWait, 2000));
    if (page.url() !== bumpedUrl || await freshCopies() !== 0 ||
        await page.$eval('#viewer', viewer => viewer.src)) {
      throw new Error(`${form}: bumper did not wait for a click`);
    }
    await page.evaluate(
        () => Object.defineProperty(
            navigator, 'onLine', {value: false, configurable: true}));
    await page.click('#bumper-open');
    await new Promise(resolveWait => setTimeout(resolveWait, 1000));
    if (page.url() !== bumpedUrl) {
      throw new Error(`${form}: bumper left while offline`);
    }
    // A second click tries anyway.
    await page.click('#bumper-open');
    await waitForUrl(page, v3 + fresh);

    // A link for a version this page does not know names that version and
    // stays put, without saving or running its script, also on a reload.
    for (const v of otherVersions) {
      const futureUrl = linkTo(`v=${v}&${fresh}`);
      await open(page, futureUrl);
      for (const load of ['open', 'reload']) {
        if (load === 'reload') {
          await page.reload({waitUntil: 'domcontentloaded', timeout: 30000});
        }
        await page.waitForFunction(
            v => document.querySelector('#poster').textContent.includes(
                `"${v}"`),
            {timeout: 30000}, v);
        await new Promise(resolveWait => setTimeout(resolveWait, 2000));
        if (page.url() !== futureUrl || await freshCopies() !== 0 ||
            await page.evaluate(
                () => document.querySelector('#viewer').src ||
                    !document.querySelector('#bumper').hidden ||
                    document.querySelector('#poster').closest('[inert]') ||
                    !document.querySelector('#share').closest('[inert]'))) {
          throw new Error(`${form}: a link for version ${v} opened on ${load}`);
        }
      }
    }
    // Its message leads back to the editor.
    await page.click('#poster a');
    await waitForUrl(page, server.origin + prefix);
    await page.waitForFunction(
        () => !document.querySelector('#compile').disabled, {timeout: 60000});

    // Off the site root, a link without a version was made where it opens,
    // so it runs there.
    await open(page, linkTo(fresh));
    await ranHere(freshName);
    await choose(page, 'good');
    await page.evaluate(name => {
      for (const key of Object.keys(localStorage)) {
        if (key.startsWith('ManifoldCAD' + name)) localStorage.removeItem(key);
      }
    }, freshName);
  }

  // Picking a version opens the current script there, as a link for that
  // version. On a prerelease page, its own major is the root's.
  const picks = {'3': siteRoot + 'v3/'};
  if (prerelease) picks[major] = siteRoot;
  for (const [v, target] of Object.entries(picks)) {
    await open(page, server.origin + prefix + '#good');
    await choose(page, sharedName);
    const copies = await savedCopies();
    await page.select('#version', v);
    await waitForUrl(page, server.origin + target + `#v=${v}&${sharedPayload}`);
    if (target === siteRoot) {
      await ranHere(sharedName);
      if (await savedCopies() !== copies) {
        throw new Error(`picking ${v} copied the script`);
      }
    }
  }

  // A name with nothing behind it here, such as another version's example,
  // opens the last script instead, and is not saved.
  const last = await page.evaluate(
      () => localStorage.getItem('ManifoldCADcurrentName'));
  await open(page, server.origin + prefix + '#No%20such%20example');
  await page.waitForFunction(
      () => !document.querySelector('#version').disabled, {timeout: 60000});
  if (await page.$eval('#current', current => current.textContent) !== last) {
    throw new Error('a name with nothing behind it did not open the last script');
  }

  // An unchanged example opens as that version's own example.
  await open(page, server.origin + prefix + '#Intro');
  await page.waitForFunction(
      () => document.querySelector('#current').textContent === 'Intro' &&
          !document.querySelector('#version').disabled,
      {timeout: 60000});
  if (await page.evaluate(
          () => localStorage.getItem('ManifoldCADNo such example')) != null) {
    throw new Error('a name with nothing behind it was saved');
  }
  await page.select('#version', '3');
  await waitForUrl(page, server.origin + siteRoot + 'v3/#Intro');

  // Reload offline from an editor page. The picker keeps the root's last
  // version.
  server.setRootVersion('6.0.0');
  await open(page, server.origin + prefix + '#good');
  await page.waitForFunction(
      () => document.querySelector('#current').textContent === 'good',
      {timeout: 60000});
  await pickerShows(page, 6);
  server.setOffline(true);
  try {
    await page.reload({waitUntil: 'domcontentloaded', timeout: 15000});
  } catch {
    throw new Error('offline reload did not complete');
  }
  await pickerShows(page, 6);
  await choose(page, 'good');
  if (await run(page) !== 'done')
    throw new Error('offline reload did not run a cached model');
  await choose(page, 'bad');
  if (await run(page) !== 'error')
    throw new Error('offline bad model did not report an error');
  await choose(page, 'good');
  if (await run(page) !== 'done') {
    throw new Error('offline model did not recover after a runtime error');
  }

  await page.goto('about:blank');
  try {
    await page.goto(
        linkForms['web+manifoldcad: link'](
            `v=${ownVersion}&` +
            encodeURIComponent('opened<code>' + scripts.good)),
        {waitUntil: 'domcontentloaded', timeout: 15000});
  } catch {
    throw new Error('offline web+manifoldcad: link did not load');
  }
  await page.waitForFunction(
      () => document.querySelector('#current').textContent === 'opened' &&
          document.querySelector('#viewer').src &&
          !document.querySelector('#compile').classList.contains('cancel'),
      {timeout: 60000});

  // A script whose name looks like a protocol link reloads as itself.
  await choose(page, 'open=foo');
  await page.reload({waitUntil: 'domcontentloaded', timeout: 15000});
  await page.waitForFunction(
      () => document.querySelector('#current').textContent === 'open=foo',
      {timeout: 30000});

  // A first visit to alpha/ under the site root's worker still works offline
  // once alpha/'s own worker has taken over.
  server.setOffline(false);
  const context = await browser.createBrowserContext();
  const visitor = await context.newPage();
  await visitor.evaluateOnNewDocument(noteServedBy);
  for (const deployment of [siteRoot, prefix]) {
    await visitor.goto(
        server.origin + deployment,
        {waitUntil: 'domcontentloaded', timeout: 30000});
    await visitor.waitForFunction(
        worker => window.servedBy === worker &&
            !sessionStorage.getItem(
                'manifoldcad-sw-controller-refresh:' +
                new URL('./', location.href).href),
        {timeout: 60000},
        server.origin + deployment + 'service-worker.js');
  }
  // Let the editor finish loading online first.
  await visitor.waitForFunction(
      () => !document.querySelector('#version').disabled, {timeout: 60000});
  await new Promise(resolveWait => setTimeout(resolveWait, 3000));
  server.setOffline(true);
  await visitor.reload({waitUntil: 'domcontentloaded', timeout: 15000});
  try {
    // The picker is enabled once the editor has loaded. Each request first
    // waits out the worker's network timeout.
    await visitor.waitForFunction(
        () => !document.querySelector('#version').disabled, {timeout: 120000});
  } catch {
    throw new Error('alpha/ first opened under the root worker failed offline');
  }
  await context.close();
  console.log(
      'PASS versioned links, offline reload, run-after-error and web+manifoldcad: link');
} finally {
  await browser.close();
  await server.stop();
}
