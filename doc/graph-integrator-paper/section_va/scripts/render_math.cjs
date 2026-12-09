// render_math.cjs va_section.src.html va_section.html : the source's $$...$$ as display KaTeX, then its $...$
// inline, as HTML alone (output 'html'), the form the page serves; KaTeX is found by NODE_PATH or in a
// node_modules beside the working folder (npm install katex@0.16).
const fs = require('fs');
const katex = require('katex');
let s = fs.readFileSync(process.argv[2], 'utf8');
s = s.replace(/\$\$([\s\S]+?)\$\$/g, (_, tex) => katex.renderToString(tex, { output: 'html', displayMode: true, throwOnError: true }));
s = s.replace(/\$([^$]+)\$/g, (_, tex) => katex.renderToString(tex, { output: 'html', throwOnError: true }));
fs.writeFileSync(process.argv[3], s);
