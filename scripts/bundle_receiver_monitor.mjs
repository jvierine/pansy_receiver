// Bundle against the already pinned runtime; this does not rebuild WASM.
import fs from 'node:fs';
import path from 'node:path';
import {createHash} from 'node:crypto';
import {execFileSync} from 'node:child_process';
const root=path.resolve(new URL('..',import.meta.url).pathname),web=path.join(root,'web');
const esbuild=process.env.PANSY_ESBUILD_BIN||'esbuild';
const temporary=path.join(web,'monitor.bundle.js');
execFileSync(esbuild,[path.join(web,'monitor.js'),'--bundle','--format=esm','--external:../pkg/releases/*',`--outfile=${temporary}`],{stdio:'inherit'});
const digest=file=>createHash('sha256').update(fs.readFileSync(file)).digest('hex').slice(0,16);
const script=`monitor.${digest(temporary)}.js`,style=`monitor.${digest(path.join(web,'monitor.css'))}.css`;
fs.mkdirSync(path.join(web,'assets'),{recursive:true});
fs.renameSync(temporary,path.join(web,'assets',script));
fs.copyFileSync(path.join(web,'monitor.css'),path.join(web,'assets',style));
const file=path.join(web,'index.html');
fs.writeFileSync(file,fs.readFileSync(file,'utf8').replace(/assets\/monitor\.[0-9a-f]+\.js/g,`assets/${script}`).replace(/assets\/monitor\.[0-9a-f]+\.css/g,`assets/${style}`));
console.log(script,style);
