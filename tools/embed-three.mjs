// Rebuilds the embedded Three.js in index.html so the page stays self-contained.
// It finds every THREE.<Name> the page's own code uses, bundles just those from
// Three.js r160 with esbuild (tree-shaken, minified) and swaps the result in
// between the EMBEDDED-THREE markers.
//
// Usage, from the repository root:
//   npm install --no-save three@0.160.0 esbuild
//   node tools/embed-three.mjs
import { readFileSync, writeFileSync } from 'node:fs';
import { build } from 'esbuild';

const START = '<!-- EMBEDDED-THREE:START -->';
const END = '<!-- EMBEDDED-THREE:END -->';
const html = readFileSync('index.html', 'utf8');
const a = html.indexOf(START), b = html.indexOf(END);
if (a < 0 || b < a) throw new Error('EMBEDDED-THREE markers not found in index.html');

const appCode = html.slice(0, a) + html.slice(b);
const names = [...new Set(appCode.match(/\bTHREE\.([A-Za-z_]\w*)/g).map(s => s.slice(6)))].sort();

const out = await build({
  stdin: { contents: `export { ${names.join(', ')} } from 'three';`, resolveDir: process.cwd() },
  bundle: true, format: 'iife', globalName: 'THREE', minify: true,
  legalComments: 'none', write: false,
});
const lib = out.outputFiles[0].text.trim();
if (lib.includes('</script')) throw new Error('bundle contains </script');

const block = `${START}
<!-- Three.js r160, embedded so the page works offline. Tree-shaken to: ${names.join(', ')}.
     Regenerate with tools/embed-three.mjs after using a new THREE.* class. -->
<script>
/**
 * @license
 * Copyright 2010-2023 Three.js Authors
 * SPDX-License-Identifier: MIT
 */
${lib}
</script>
`;
writeFileSync('index.html', html.slice(0, a) + block + html.slice(b));
console.log(`Embedded ${names.length} classes, ${(lib.length / 1024).toFixed(0)} KB`);
