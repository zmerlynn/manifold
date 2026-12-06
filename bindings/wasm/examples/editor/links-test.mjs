// Browser test for the editor's versioned links and version picker. The
// build is served as the root and as v3/ of a site one folder deep, like the
// deployments on a fork's preview.
import {existsSync} from 'node:fs';
import {readFile, stat} from 'node:fs/promises';
import {createServer} from 'node:http';
import {extname, relative, resolve} from 'node:path';
import puppeteer from 'puppeteer-core';

const host = 'manifoldcad.test';
const siteRoot = '/manifold/';
const v3 = siteRoot + 'v3/';
const dist = resolve('dist');
const chrome = process.env.CHROME_BIN ?? '/usr/bin/google-chrome';
// Shared, so its name and source carry characters the link must escape, and
// its name starts like a version.
const sharedName = 'v=3&x = 50% &';
const scripts = {
  good: `import {Manifold} from 'manifold-3d/manifoldCAD';
export default Manifold.cube(2);
`,
  [sharedName]: `import {Manifold} from 'manifold-3d/manifoldCAD';
// 10 % 3 & a=b #c
export default Manifold.cube(2);
`,
  'v=3&foo': `import {Manifold} from 'manifold-3d/manifoldCAD';
export default Manifold.cube(4);
`,
};
const {version} =
    JSON.parse(await readFile(resolve('../../package.json'), 'utf8'));
if (!/^3\.\d+\.\d+$/.test(version)) {
  throw new Error(`this test is for a 3.x release, not ${version}`);
}

if (!existsSync(chrome)) {
  if (process.env.CI) throw new Error(`Chrome not found at ${chrome}`);
  console.log(`links test skipped: Chrome not found at ${chrome}`);
  process.exit(0);
}

const contentTypes = {
  '.css': 'text/css',
  '.html': 'text/html',
  '.js': 'application/javascript',
  '.json': 'application/json',
  '.wasm': 'application/wasm',
};

// Like the root's worker before versioned folders: it answers from the
// network, falling back to one cache shared by every folder.
const olderWorker = `
self.addEventListener('install', e => e.waitUntil(self.skipWaiting()));
self.addEventListener('activate', e => e.waitUntil(self.clients.claim()));
self.addEventListener('fetch', e => {
  if (e.request.method !== 'GET') return;
  e.respondWith(fetch(e.request).then(async response => {
    if (response.ok) {
      const cache = await caches.open('manifoldCAD-cache-v4');
      await cache.put(e.request, response.clone());
    }
    return response;
  }).catch(async () => (await caches.match(e.request)) ?? Response.error()));
});
`;

function startServer() {
  const sockets = new Set();
  const requests = [];
  // The root's version.json: the build's own, another version's, or none.
  let rootVersion = 'own';
  // Offline, every request fails, or with 'stall' never gets an answer.
  let offline = false;
  // Serves an older root worker at the same URL instead of the build's.
  let oldRootWorker = false;
  const server = createServer(async (request, response) => {
    if (offline === 'stall') return;
    if (offline) {
      request.socket.destroy();
      return;
    }
    const url = new URL(request.url, 'http://unused');
    requests.push(url.pathname);
    const inV3 = url.pathname.startsWith(v3);
    const path = url.pathname.startsWith(siteRoot) ?
        url.pathname.slice((inV3 ? v3 : siteRoot).length) :
        null;
    if (!inV3 && path === 'service-worker.js' && oldRootWorker) {
      response.writeHead(200, {
        'Cache-Control': 'no-cache',
        'Content-Type': 'text/javascript',
      });
      response.end(olderWorker);
      return;
    }
    if (!inV3 && path === 'version.json' && rootVersion !== 'own') {
      if (rootVersion) {
        response.writeHead(200, {'Content-Type': 'application/json'});
        response.end(JSON.stringify({version: rootVersion}));
      } else {
        response.writeHead(404);
        response.end('not found');
      }
      return;
    }
    const file = path == null ? dist : resolve(dist, path || 'index.html');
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
      requests,
      setRootVersion: version => {
        rootVersion = version;
      },
      setOffline: value => {
        offline = value;
      },
      setOldRootWorker: value => {
        oldRootWorker = value;
      },
      stop: () => new Promise(resolveStop => {
        for (const socket of sockets) socket.destroy();
        server.close(resolveStop);
      }),
    });
  }));
}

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

// The picker lists majors from 3 up to `newest`, then alpha, with v3 picked.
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
  if (picked !== '3') throw new Error(`picker picked ${picked}`);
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
  // Another cache on the site, older than any deployment's, holds the root's
  // version.json too. Offline, each worker answers from its own cache only.
  await page.goto(server.origin + siteRoot + 'manifest.json');
  await page.evaluate(async url => {
    const other = await caches.open('other');
    await other.put(url, new Response('{"version": "9.0.0"}'));
  }, server.origin + siteRoot + 'version.json');

  // Each deployment loads only its own files, plus the root's version.json
  // (and the workers' update checks), and its own worker serves its
  // pages.
  server.setRootVersion('');
  for (const deployment of [v3, siteRoot, v3]) {
    // Let the last page's late requests land first.
    await page.goto('about:blank');
    await new Promise(resolveWait => setTimeout(resolveWait, 3000));
    server.requests.length = 0;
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
    const outside = server.requests.filter(
        path => !path.startsWith(deployment) ||
            (deployment === siteRoot && path.startsWith(v3)));
    if (outside.some(
            path => path !== siteRoot + 'version.json' &&
                !path.endsWith('/service-worker.js'))) {
      throw new Error(`${deployment} loaded ${outside}`);
    }
  }
  // Without the root's version.json, the picker lists v3 and alpha.
  await pickerShows(page, 3);
  // With it, up to the root's major.
  server.setRootVersion('4.0.0');
  await page.reload({waitUntil: 'domcontentloaded', timeout: 30000});
  await pickerShows(page, 4);
  server.setRootVersion('own');
  await page.reload({waitUntil: 'domcontentloaded', timeout: 30000});
  await pickerShows(page, 3);

  // Share names version 3 ahead of the model.
  await choose(page, sharedName);
  await page.evaluate(() => {
    navigator.clipboard.writeText = text => {
      window.copied = text;
      return Promise.resolve();
    };
  });
  await page.click('#share');
  const shared = new URL(await page.evaluate(() => window.copied));
  const sharedPayload = shared.hash.substring('#v=3&'.length);
  if (!shared.hash.startsWith('#v=3&') ||
      decodeURIComponent(sharedPayload) !==
          sharedName + '<code>' + scripts[sharedName]) {
    throw new Error(`share wrote ${shared}`);
  }
  // Share writes the link on the site root, whichever folder it runs in, and
  // the root opens it.
  if (shared.origin + shared.pathname !== server.origin + siteRoot) {
    throw new Error(`share wrote ${shared}, not on the site root`);
  }
  await open(page, shared.href);
  await page.waitForFunction(
      name => document.querySelector('#current').textContent === name,
      {timeout: 60000}, sharedName);

  const copiesOf = name => page.evaluate(
      name => Object.keys(localStorage)
                  .filter(key => key.startsWith('ManifoldCAD' + name))
                  .length,
      name);
  const savedCopies = () => copiesOf(sharedName);
  // A link this page has never seen, so opening it would save it.
  const freshName = 'v=3&y = 50% &';
  const fresh =
      encodeURIComponent(freshName + '<code>' + scripts[sharedName]);
  const freshCopies = () => copiesOf(freshName);
  const ranHere = name => page.waitForFunction(
      name => document.querySelector('#current').textContent === name &&
          document.querySelector('#viewer').src &&
          !document.querySelector('#compile').classList.contains('cancel'),
      {timeout: 60000}, name);
  const halted = async (url, v) => {
    await page.waitForFunction(
        v => document.querySelector('#poster').textContent.includes(`"${v}"`),
        {timeout: 30000}, v);
    await new Promise(resolveWait => setTimeout(resolveWait, 2000));
    if (page.url() !== url ||
        await page.evaluate(
            () => document.querySelector('#viewer').src ||
                !document.querySelector('#bumper').hidden ||
                !document.querySelector('#share').closest('[inert]'))) {
      throw new Error(`a link for version ${v} opened at ${url}`);
    }
  };

  for (const deployment of [siteRoot, v3]) {
    const here = server.origin + deployment;
    // A script name in the hash stays put, even one that looks versioned.
    for (const name of ['Intro', 'v=3&foo']) {
      await open(page, here + '#' + name);
      await page.waitForFunction(
          file => document.querySelector('#current').textContent === file, {},
          name);
      if (page.url() !== here + '#' + name ||
          await page.$eval('#bumper', bumper => !bumper.hidden)) {
        throw new Error(`${deployment}: script name ${name} moved`);
      }
    }

    // A v3 link runs here. The shared script is already here, so the link
    // opens it rather than a copy.
    const copies = await savedCopies();
    await open(page, here + '#v=3&' + sharedPayload);
    await ranHere(sharedName);
    if (await savedCopies() !== copies) {
      throw new Error(`${deployment}: a link copied a script it already has`);
    }
    // A different script under that name runs as a copy.
    await open(
        page,
        here + '#v=3&' +
            encodeURIComponent(sharedName + '<code>' + scripts.good));
    await page.waitForFunction(
        name => document.querySelector('#current')
                    .textContent.startsWith(name + ' ') &&
            document.querySelector('#viewer').src &&
            !document.querySelector('#compile').classList.contains('cancel'),
        {timeout: 60000}, sharedName);

    // From here on the links carry a script this page has never seen.
    // A link for another version goes straight to its deployment with the
    // same hash, without saving the script here. The root takes a newer
    // major, and says so when it is not newer than the root either.
    for (const [v, target] of [['alpha', siteRoot + 'alpha/'], ['4', siteRoot]]) {
      await open(page, here + `#v=${v}&${fresh}`);
      const url = server.origin + target + `#v=${v}&${fresh}`;
      await waitForUrl(page, url);
      if (target === siteRoot) await halted(url, v);
      if (await freshCopies() !== 0) {
        throw new Error(`${deployment}: a v=${v} link saved its script here`);
      }
    }

    // A version with no deployment stays put, without saving or running its
    // script.
    for (const v of ['3.0', '3.5', '2', '']) {
      const url = here + `#v=${v}&${fresh}`;
      await open(page, url);
      await halted(url, v);
      if (await freshCopies() !== 0) {
        throw new Error(`${deployment}: a v=${v} link saved its script here`);
      }
    }
  }

  // On the root, a link without a version waits on the bumper, which offers
  // the link with v=3 and opens v3/ on a click. Nothing runs behind it.
  const bumpedUrl = server.origin + siteRoot + '#' + fresh;
  await open(page, bumpedUrl);
  await page.waitForSelector('#bumper:not([hidden])', {timeout: 30000});
  if (!await page.evaluate(
          () => document.querySelector('.page').inert &&
              document.activeElement.closest('#bumper'))) {
    throw new Error('bumper does not hold the focus');
  }
  const offered = await page.$eval('#bumper-link', input => input.value);
  if (offered !== server.origin + siteRoot + '#v=3&' + fresh) {
    throw new Error(`bumper offered ${offered}`);
  }
  await new Promise(resolveWait => setTimeout(resolveWait, 2000));
  if (page.url() !== bumpedUrl || await freshCopies() !== 0 ||
      await page.$eval('#viewer', viewer => viewer.src)) {
    throw new Error('bumper did not wait for a click');
  }
  // Off the root, such a link was made for v3 where it opens, so it runs.
  const oldLink = server.origin + v3 + '#' + fresh;
  await page.click('#bumper-open');
  await waitForUrl(page, oldLink);
  await ranHere(freshName);
  if (await freshCopies() !== 1) {
    throw new Error('a link without a version did not run on v3/');
  }

  // Picking a version opens the current script there, as a link for that
  // version.
  server.setRootVersion('4.0.0');
  for (const [v, target] of [['alpha', siteRoot + 'alpha/'], ['4', siteRoot]]) {
    await open(page, server.origin + v3 + '#good');
    await choose(page, sharedName);
    await pickerShows(page, 4);
    await page.select('#version', v);
    await waitForUrl(page, server.origin + target + `#v=${v}&${sharedPayload}`);
  }

  // A name with nothing behind it here, such as another version's example,
  // opens the last script instead, and is not saved.
  const last = await page.evaluate(
      () => localStorage.getItem('ManifoldCADcurrentName'));
  await open(page, server.origin + v3 + '#No%20such%20example');
  await page.waitForFunction(
      () => !document.querySelector('#version').disabled, {timeout: 60000});
  if (await page.$eval('#current', current => current.textContent) !== last) {
    throw new Error('a name with nothing behind it did not open the last script');
  }

  // An unchanged example opens as that version's own example.
  await open(page, server.origin + v3 + '#Intro');
  await page.waitForFunction(
      () => document.querySelector('#current').textContent === 'Intro' &&
          !document.querySelector('#version').disabled,
      {timeout: 60000});
  if (await page.evaluate(
          () => localStorage.getItem('ManifoldCADNo such example')) != null) {
    throw new Error('a name with nothing behind it was saved');
  }
  await page.select('#version', 'alpha');
  await waitForUrl(page, server.origin + siteRoot + 'alpha/#Intro');

  // Offline, the picker keeps the root's last version.
  await open(page, server.origin + v3 + '#good');
  await pickerShows(page, 4);
  server.setOffline(true);
  await page.reload({waitUntil: 'domcontentloaded', timeout: 30000});
  await pickerShows(page, 4);

  // A first visit to v3/ under the site root's worker still works offline
  // once v3/'s own worker has taken over.
  server.setOffline(false);
  const context = await browser.createBrowserContext();
  const visitor = await context.newPage();
  await visitor.evaluateOnNewDocument(noteServedBy);
  for (const deployment of [siteRoot, v3]) {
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
  // A stalled network falls back to v3/'s own cache.
  server.setOffline('stall');
  await visitor.reload({waitUntil: 'domcontentloaded', timeout: 60000});
  try {
    // The picker is enabled once the editor has loaded.
    await visitor.waitForFunction(
        () => !document.querySelector('#version').disabled, {timeout: 120000});
  } catch {
    throw new Error('v3/ first opened under the root worker failed offline');
  }
  await context.close();
  server.setOffline(false);

  // A share link opened in a fresh browser runs its model.
  const firstContext = await browser.createBrowserContext();
  const first = await firstContext.newPage();
  await first.goto(
      server.origin + v3 + '#v=3&' +
          encodeURIComponent('shared<code>' + scripts.good),
      {waitUntil: 'domcontentloaded', timeout: 30000});
  await first.waitForFunction(
      () => document.querySelector('#current').textContent === 'shared' &&
          document.querySelector('#viewer').src &&
          !document.querySelector('#compile').classList.contains('cancel'),
      {timeout: 60000});
  await firstContext.close();
  // A root last served by an older worker at the same URL works offline once
  // this build's worker has taken over.
  server.setOldRootWorker(true);
  const oldContext = await browser.createBrowserContext();
  const returning = await oldContext.newPage();
  await returning.evaluateOnNewDocument(() => sessionStorage.setItem(
      'loads', String(Number(sessionStorage.getItem('loads')) + 1)));
  await returning.goto(
      server.origin + siteRoot,
      {waitUntil: 'domcontentloaded', timeout: 30000});
  await returning.waitForFunction(
      () => navigator.serviceWorker.controller &&
          !document.querySelector('#version').disabled,
      {timeout: 60000});
  await returning.reload({waitUntil: 'domcontentloaded', timeout: 30000});
  await returning.waitForFunction(
      () => !document.querySelector('#version').disabled, {timeout: 60000});
  await new Promise(resolveWait => setTimeout(resolveWait, 3000));
  server.setOldRootWorker(false);
  const loadsBefore =
      await returning.evaluate(() => Number(sessionStorage.getItem('loads')));
  await returning.reload({waitUntil: 'domcontentloaded', timeout: 30000});
  // The new worker takes over, and the page reloads once under it.
  await returning.waitForFunction(
      before => Number(sessionStorage.getItem('loads')) === before + 2 &&
          !document.querySelector('#version').disabled,
      {timeout: 60000}, loadsBefore);
  await new Promise(resolveWait => setTimeout(resolveWait, 5000));
  const [loads, marker] = await returning.evaluate(
      root => [
        Number(sessionStorage.getItem('loads')),
        sessionStorage.getItem('manifoldcad-sw-controller-refresh:' + root),
      ],
      server.origin + siteRoot);
  if (loads !== loadsBefore + 2 || marker) {
    throw new Error('the root did not reload exactly once under its worker');
  }
  server.setOffline(true);
  await returning.reload({waitUntil: 'domcontentloaded', timeout: 60000});
  try {
    await returning.waitForFunction(
        () => !document.querySelector('#version').disabled, {timeout: 60000});
  } catch {
    throw new Error('the root failed offline after an older worker');
  }
  server.setOffline(false);
  await oldContext.close();

  console.log('PASS versioned links, bumper, version picker and v3/ paths');
} finally {
  await browser.close();
  await server.stop();
}
