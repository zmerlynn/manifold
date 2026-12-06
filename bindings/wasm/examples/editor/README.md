## Local development

First, follow the directions in the root README to get your C++ build environment set up and working for WASM.

To develop the manifoldCAD.org editor as well as our other example pages, run
```
npm run dev
```
which will serve the pages, watch for changes, and automatically rebuild and refresh. This build step doesn't do TS type-checking, so to verify everything is correct (beyond VSCode's TS linting), run
```
npm run build
```
See `package.json` for other useful scripts.

## Bundle Analyzer

To generate a bundle analysis report, run:

On Windows PowerShell:
	$env:ANALYZE=1; npm run build

On Linux/macOS:
	ANALYZE=1 npm run build

This will include the analyzer in the build and output a report.

## Links to models

A shareable link carries a model in its hash: `#v=<version>&<name><code><source>`, where `<name><code><source>` is URI-encoded as a whole. The installed app also handles `web+manifoldcad:<payload>` links, where `<payload>` is the same as that hash, so `web+manifoldcad:v=4&Box%3Ccode%3E...` opens the same model as `https://manifoldcad.org/#v=4&Box%3Ccode%3E...`. A payload without `<code>` names an existing script or example, such as `web+manifoldcad:Intro`, and never carries `v=`.

`<version>` is the major version of the API the model was written for, such as `v=4`, or `v=alpha` for a prerelease build. Share writes this page's. A link opens here if its version matches this page. A prerelease page also opens links for its major, and `alpha/` opens `v=alpha` links even while it holds a release build. Otherwise the page opens the same link on that version's deployment: `alpha/`, `v<major>/` for a major older than this page's, or the site root for a newer one, since the root serves the newest major. A version with no deployment, or whose deployment is this page, says that version is not available here, and does not load or run the model. Older links have no `v=`. On the site root, where they were made for version 3, they show a page that offers the same link with `v=3` to save, then open on `v3/` after a click. Anywhere else they run where they were made.

The version picker next to Run lists the majors from 3 up to the one in the site root's `version.json`, which every build writes, plus alpha. Picking one opens the current script on that version's deployment, as a link with that version.
