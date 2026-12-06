// Browser regression test for the editor's versioned links and its service
// worker's stalled-network fallback. The build is served as alpha/ of a site
// one folder deep, like the deployed alpha on a fork's preview.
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
// A prerelease page also opens links for its major.
const runVersions = prerelease ? ['alpha', major] : [major];
// Versions this page cannot open: another major, and anything finer.
const otherVersions = [String(Number(major) + 1), `${major}.0`, '3.5', ''];
if (!prerelease) otherVersions.push('alpha');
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
  const server = createServer(async (request, response) => {
    if (offline) return;
    const url = new URL(request.url, 'http://unused');
    if (!url.pathname.startsWith(prefix)) {
      response.writeHead(404);
      response.end('not found');
      return;
    }
    const name = url.pathname.slice(prefix.length) || 'index.html';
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
      goOffline: () => {
        offline = true;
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
  const page = await browser.newPage();
  await page.evaluateOnNewDocument(seed => {
    for (const [name, code] of Object.entries(seed)) {
      localStorage.setItem('ManifoldCAD' + name, code);
    }
    localStorage.setItem('ManifoldCADsafe', 'false');
  }, scripts);
  await page.goto(
      server.origin + prefix, {waitUntil: 'domcontentloaded', timeout: 30000});
  await page.waitForFunction(
      () => navigator.serviceWorker.controller &&
          !sessionStorage.getItem('manifoldcad-sw-controller-refresh'),
      {timeout: 30000});
  await page.reload({waitUntil: 'domcontentloaded', timeout: 30000});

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
  const linkForms = {
    'share link': hash => server.origin + prefix + '#' + hash,
    // Chrome escapes the link like encodeURIComponent into the handler's %s.
    'web+manifoldcad: link': hash => handler.url.replace(
        '%s', encodeURIComponent('web+manifoldcad:' + hash)),
  };
  for (const [form, linkTo] of Object.entries(linkForms)) {
    // A link for this version runs here, as a copy of the shared script.
    for (const v of runVersions) {
      await open(page, linkTo(`v=${v}&${sharedPayload}`));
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
          scripts[sharedName]) {
        throw new Error(`${form}: v=${v} opened a different script`);
      }
    }

    // A v3 link goes straight to v3/, without its version and without
    // saving the script here.
    const old = sharedPayload;
    const savedCopies = () => page.evaluate(
        name => Object.keys(localStorage)
                    .filter(key => key.startsWith('ManifoldCAD' + name))
                    .length,
        sharedName);
    const copies = await savedCopies();
    await open(page, linkTo(`v=3&${old}`));
    await waitForUrl(page, v3 + old);
    if (await savedCopies() !== copies) {
      throw new Error(`${form}: a v3 link saved its script here`);
    }

    // Offline, it waits for a connection first, and offers to try anyway.
    const offline = await page.evaluateOnNewDocument(
        () => Object.defineProperty(
            navigator, 'onLine',
            {get: () => window.backOnline === true, configurable: true}));
    const stayUrl = linkTo(`v=3&${old}`);
    await open(page, stayUrl);
    await page.removeScriptToEvaluateOnNewDocument(offline.identifier);
    await new Promise(resolveWait => setTimeout(resolveWait, 2000));
    if (page.url() !== stayUrl ||
        await page.$eval('#poster a', link => link.href) !== v3 + old) {
      throw new Error(`${form}: an offline v3 link did not wait`);
    }
    await page.evaluate(() => {
      window.backOnline = true;
      window.dispatchEvent(new Event('online'));
    });
    await waitForUrl(page, v3 + old);

    // A link without a version waits on the bumper, which offers the link
    // with v=3 and opens v3/ on a click.
    const bumpedUrl = linkTo(old);
    await open(page, bumpedUrl);
    await page.waitForSelector('#bumper:not([hidden])', {timeout: 30000});
    if (!await page.evaluate(
            () => document.querySelector('.page').inert &&
                document.activeElement.closest('#bumper'))) {
      throw new Error(`${form}: bumper does not hold the focus`);
    }
    const offered = await page.$eval('#bumper-link', input => input.value);
    if (offered !== server.origin + siteRoot + '#v=3&' + old) {
      throw new Error(`${form}: bumper offered ${offered}`);
    }
    await stubClipboard(page);
    await page.click('#bumper-copy');
    if (await page.evaluate(() => window.copied) !== offered) {
      throw new Error(`${form}: bumper did not copy its link`);
    }
    await new Promise(resolveWait => setTimeout(resolveWait, 2000));
    if (page.url() !== bumpedUrl || await savedCopies() !== copies) {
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
    await waitForUrl(page, v3 + old);

    // A link for a version this page does not know names that version and
    // stays put, without saving or running its script, also on a reload.
    for (const v of otherVersions) {
      const futureUrl = linkTo(`v=${v}&${sharedPayload}`);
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
        if (page.url() !== futureUrl || await savedCopies() !== copies ||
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
  }

  // Reload offline from an editor page.
  await open(page, server.origin + prefix + '#good');
  await page.waitForFunction(
      () => document.querySelector('#current').textContent === 'good',
      {timeout: 60000});
  server.goOffline();
  try {
    await page.reload({waitUntil: 'domcontentloaded', timeout: 15000});
  } catch {
    throw new Error('offline reload did not complete');
  }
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
  console.log(
      'PASS versioned links, offline reload, run-after-error and web+manifoldcad: link');
} finally {
  await browser.close();
  await server.stop();
}
