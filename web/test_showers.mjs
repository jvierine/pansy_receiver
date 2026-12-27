import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {active,hammer,solarLongitude} from './showers.mjs';
const catalogue=JSON.parse(readFileSync(new URL('./iau_showers.json',import.meta.url)));
const sun=solarLongitude(1798369368.377252-43200);
assert.ok(Math.abs(sun-275.18781453405427)<1e-6);
const rows=[['X','Test',350,10,null,359,10],['X','Test',null,null,2,1,20]];
const [mean]=active(rows,0);
assert.equal(mean.lat,15);
assert.ok(Math.abs(Math.sin(mean.lon*Math.PI/180))<1e-10);
assert.equal(active(rows,8)[0].lat,10);
assert.equal(active(rows,15).length,0);
assert.deepEqual(hammer(270,0),[.5,.5]);
assert.ok(hammer(300,30)[0]<.5 && hammer(300,30)[1]>.5);
for(const list of Object.values(catalogue)){
 assert.ok(list.length>100);
 const selected=active(list,sun);
 assert.ok(selected.length>0);
 assert.equal(new Set(selected.map(s=>s.code)).size,selected.length);
 assert.ok(selected.every(s=>Number.isFinite(s.lon)&&Math.abs(s.lat)<=90));
}
