'use strict';
const fs=require('node:fs'),path=require('node:path'),zlib=require('node:zlib');
const {atlas39,source}=require('../P48_ATLAS_TRANSFER_43_44_20261127/verify.js');
const raw=zlib.gunzipSync(fs.readFileSync(path.join(source,'witness.gz')));
const read=name=>JSON.parse(fs.readFileSync(path.join(source,name),'utf8'));
const h=atlas39(new Int8Array(raw.buffer,raw.byteOffset,raw.byteLength),read('gram.json'),read('gens.json'));
process.stdout.write(h.join(' ')+'\n');
