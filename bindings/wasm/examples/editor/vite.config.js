// vite.config.js
import {readFileSync} from 'fs'
import {resolve} from 'path'
import {defineConfig} from 'vite'
import viteBundleAnalyzer from 'vite-bundle-analyzer';
import {viteStaticCopy} from 'vite-plugin-static-copy'

// Links and the version picker name the library's version.
const {version} =
    JSON.parse(readFileSync(resolve(__dirname, '../../package.json'), 'utf8'));

export default defineConfig({
  define: {
    __MANIFOLD_VERSION__: JSON.stringify(version),
  },
  worker: {format: 'es'},
  // Relative so a build works from any path.
  base: './',
  server: {
    // `npm run dev`
    headers: {
      'Cross-Origin-Embedder-Policy': 'require-corp',
      'Cross-Origin-Opener-Policy': 'same-origin',
    },
    fs: {allow: [resolve(__dirname, '..')]}
  },
  preview: {
    // `npm run preview`
    headers: {
      'Cross-Origin-Embedder-Policy': 'require-corp',
      'Cross-Origin-Opener-Policy': 'same-origin',
    },
  },
  plugins: [
    viteStaticCopy({
      targets: [
        // If type declaration files are missing, the web editor can't
        // load them, and type validation won't work for our core modules.
        {
          src: './node_modules/manifold-3d/dist/manifoldCAD.d.ts',
          dest: './',  // Targets are relative to 'dist'.
        },
        {
          src: './node_modules/manifold-3d/dist/manifoldCADGlobals.d.ts',
          dest: './',
        }
      ],
    }),
    {
      // Every deployment's version picker reads the site root's copy.
      name: 'version-json',
      generateBundle() {
        this.emitFile({
          type: 'asset',
          fileName: 'version.json',
          source: JSON.stringify({version}) + '\n',
        });
      },
    },
    process.env.ANALYZE ? viteBundleAnalyzer() : null
  ].filter(Boolean),
  resolve: {
    alias: {
      path: resolve(
          __dirname,
          './node_modules/rollup-plugin-node-polyfills/polyfills/path.js')
    }
  },
  build: {
    target: 'esnext',
    sourcemap: 'hidden',
    rollupOptions: {
      input: {
        manifoldCAD: resolve(__dirname, 'index.html'),
      },
      output: {
        entryFileNames: `assets/[name].js`,
        chunkFileNames: `assets/[name].js`,
        assetFileNames: `assets/[name].[ext]`
      }
    }
  },
})
