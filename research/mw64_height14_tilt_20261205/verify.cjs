"use strict";

const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const crypto = require("node:crypto");
const vm = require("node:vm");

const parentFile = path.join(__dirname, "../mw64_jet_parity_20261204/verify_dual_norm2_coupled.cjs");
const source = fs.readFileSync(parentFile);
assert.equal(crypto.createHash("sha1").update("blob " + source.length + "\0").update(source).digest("hex"),
    "d2d049753146bdbe125e6f59b57da4e36dc5c785");
const parent = {exports: {}};
vm.runInNewContext(source.toString("utf8") + `
module.exports.inputs = { F, P, U0, v, w, ext, hDiff, verifyRational, verifyPoint, cube };
`, {module: parent, console: {log() {}}}, {filename: parentFile});

const {result, resultTight} = parent.exports;
assert(result.pass && result.minimum === 16 && result.gramDetPowerOf2 === 76);
assert(result.tagRank === 10 && result.kernelRestrictedRank === 2 && result.radicalQZero);
assert(result.anisotropicPair.every(x => x === 1) && resultTight.pass);
const {F, P, U0, v, w, ext, hDiff, verifyRational, verifyPoint, cube} = parent.exports.inputs;
const {exp, mul, pow, sq, rt, r4, tr} = F;
const elements = Array.from({length: 1024}, (_, i) => i);
const as4 = elements.map(() => []);
for (const x of elements) as4[sq[sq[x]] ^ x].push(x);

// Solve y^2+y = x^3+t^33 at one finite pole placed at t=0.
// x=A^2+B with A Laurent (-1..6) and B odd polynomial (1..9).
function poleZeroChart() {
    const out = [], counts = [0, 0, 0, 0];
    const A = new Uint16Array(8), B = new Uint16Array(10);
    const a = i => A[i + 1] || 0, b = i => B[i] || 0;
    function coeff(j) {
        let c = j === 33 ? 1 : 0;
        for (let i = -1; i <= 6; i++) {
            const u = a(i);
            c ^= mul(sq[u], a(j - 2*i)) ^ mul(u, b(j - i)) ^ mul(sq[sq[u]], b(j - 4*i));
        }
        for (let i = 1; i <= 9; i += 2) c ^= mul(sq[b(i)], b(j - 2*i));
        return c;
    }
    function residual(j) {
        let c = 0, steps = 0;
        for (let k = j; -3 <= k && k <= 33; k *= 2) {
            let t = coeff(k);
            for (let i = 0; i < steps; i++) t = rt[t];
            c ^= t;
            steps++;
        }
        return c;
    }
    function recover() {
        const x = Array(15).fill(0);
        for (let i = -1; i <= 6; i++) x[2*i + 2] ^= sq[a(i)];
        for (let j = 1; j <= 9; j += 2) x[j + 2] ^= b(j);
        // Multiply the curve equation by t^6. Recover the y numerator
        // coefficients from the highest and lowest exponents first.
        const rhs = P.add(cube(x), P.mono(39)), y = Array(22).fill(0);
        for (let j = rhs.length-1; j > 6; j--) if (rhs[j]) {
            assert.equal(j % 2, 0);
            y[j/2] = rt[rhs[j]];
            rhs[j/2 + 3] ^= y[j/2];
        }
        for (let j = 0; j < 6; j++) if (rhs[j]) {
            assert.equal(j % 2, 0);
            y[j/2] = rt[rhs[j]];
            rhs[j/2 + 3] ^= y[j/2];
        }
        y[3] = elements.find(c => (sq[c] ^ c) === (rhs[6] || 0));
        assert.notEqual(y[3], undefined);
        verifyRational([x, y]); // checks full equation, height, pole, and jet
        return [x, y];
    }
    for (let e = 0; e < 31; e++) {
        const l = exp[e], c = r4[mul(155, pow(l, 7))];
        for (const a4 of elements) {
            counts[0]++;
            A.fill(0); B.fill(0);
            A[7] = l; A[6] = c; A[5] = a4;
            A[4] = mul(pow(c, 3), pow(l, -2)) ^ pow(l, -5);
            B[9] = pow(l, -4); B[5] = mul(pow(c, 4), pow(l, -8)); B[3] = pow(l, -16);
            B[1] = mul(pow(c, 4), B[5]) ^ mul(pow(a4, 4), B[9]);
            B[1] = mul(B[1], B[9]);
            if (!B[1]) continue;
            A[0] = pow(B[1], -1);
            A[3] = r4[mul(coeff(17), pow(l, 4))];
            for (const u of as4[mul(coeff(13), B[9])]) {
                counts[1]++;
                A[1] = 0; A[2] = mul(u, sq[l]);
                if (residual(11)) continue;
                for (const a0 of as4[mul(residual(9), pow(l, 4))]) {
                    counts[2]++;
                    A[1] = a0;
                    if (tr(coeff(0))) continue;
                    let good = true;
                    for (let j = -3; j <= 33; j += 2) {
                        if (residual(j)) { good = false; break; }
                    }
                    if (good) { counts[3]++; out.push(recover()); }
                }
            }
        }
    }
    assert.deepEqual(counts, [31744, 126852, 268, 208]);
    return {out, counts};
}

const {out, counts} = poleZeroChart();
const seeds = [];
for (const [x, y] of out) for (let e = 0; e < 11; e++) for (let k = 0; k < 3; k++) {
    const eta = exp[93*e], om = exp[341*k];
    const u = [x.map((a, j) => mul(mul(a, om), pow(eta, j - 2))),
               y.map((a, j) => mul(a, pow(eta, j - 3)))];
    verifyRational(u);
    seeds.push(u);
}
// x is unchanged by negation. All literal x coordinates really are distinct.
assert.equal(new Set(seeds.map(p => p[0].join())).size, 6864);

// Translate U0 rather than translating each of the 6864 rational points.
// With the pole back at 0, an absolute pairing is independent of the choices of signs.
const translations = new Map();
for (const beta of elements) {
    const beta33 = pow(beta, 33);
    const c = elements.find(x => (sq[x] ^ x) === beta33);
    assert.notEqual(c, undefined);
    let a = P.mono(1, pow(beta, 32)), H = [c];
    for (let j = 0; j < 5; j++) { H = P.add(H, a); a = P.sp(a); }
    const change = P.add(P.ev(P.mono(33), [beta, 1]), P.mono(33));
    assert.equal(P.add(P.add(P.sp(H), H), change).length, 0);
    const x = P.ev(U0[0], [beta, 1]), y = P.add(P.ev(U0[1], [beta, 1]), H);
    verifyPoint(x, y, 32);
    const key = x.join();
    if (translations.has(key)) {
        const diff = P.add(y, translations.get(key)[1]);
        assert(diff.length === 0 || (diff.length === 1 && diff[0] === 1));
    } else translations.set(key, [x, y]);
}
assert.equal(translations.size, 64);
const hist = {};
let largestIntegralNumerator = 0;
for (const u of translations.values()) {
    const up = ext(...u);
    for (const p of seeds) {
        const t = Math.abs(46 - hDiff(p, up)) / 2;  // |<U0,X>|, before dividing by 4
        assert(Number.isInteger(t));
        hist[t] = (hist[t] || 0) + 1;
        if (t % 4 === 0) largestIntegralNumerator = Math.max(largestIntegralNumerator, t);
    }
}
assert.equal(largestIntegralNumerator, 8);
assert.equal(Object.values(hist).reduce((a,b) => a+b, 0), 6864*64);

// w=Jv, and the two normals are n_1=U0/4, n_2=JU0/4.
const jU = [U0[0].map(x => mul(x, 237)), U0[1]];
const mixed = [U0, jU].map(n => [v, w].map(p => 46 - hDiff(p, ext(...n))));
assert.equal(mixed.flat().join(), "-8,4,4,-8"); // pairings multiplied by eight
assert.equal(hDiff(v, w), 42); // two distinct fine classes, by parity
assert.equal(pow(237, 3), 1);
assert.deepEqual(Array.from(resultTight.normalGramTimes4.slice(0,2), r => Array.from(r.slice(0,2))),
    [[8,-4],[-4,8]]);

// For the vertical Gram (7/4)A2, after cancellation the full norm is
// h + 2Q + <X,n(z)>, Q = 2(i^2-ij+j^2).
const tails = {2:0,6:0,8:0};
for (let i=-3; i<=3; i++) for (let j=-3; j<=3; j++) {
    const Q=2*(i*i-i*j+j*j);
    assert(Q >= i*i + j*j); // extends by (i-j)^2 to all i,j
    if (!Q || Q >= 10) continue;
    assert(Object.hasOwn(tails, Q));
    ++tails[Q];
    if (Q === 2) {
        assert((i % 2) || (j % 2));
        const coeff = i*(mixed[0][0]*i+mixed[0][1]*j) + j*(mixed[1][0]*i+mixed[1][1]*j);
        assert.equal(coeff, -8);
    } else if (Q === 6) assert((i % 2) || (j % 2));
    else assert(i % 2 === 0 && j % 2 === 0);
}
assert.deepEqual(tails,{2:6,6:6,8:6});
assert(7*10 > 4*16);
assert.equal(14 + 4 - largestIntegralNumerator/4, 16);
assert.equal((18-12)**2 - 2*18, 0); // (h-18)(h-8) >= 0 for h>=18
assert.equal((14-4)**2 - 6*14, 16); // h(h-14)+16 > 0 for h>=14
assert(8/4 < 4); // shift is shorter than half the minimum length of Lambda
assert.equal(8*(7+1)/4, 16);

const two = 2n;
const d65=7n*two**75n, d66=147n*two**72n;
const sq65=[two**55n, 7n], sq66=[two**60n, 147n];
const old65=[49n*two**52n, 47n], old66=[49n**2n*two**54n, 3n*47n**2n];
const unrestricted65=[two**53n,1n], unrestricted66=[two**56n,7n];
const lt=(a,b)=>a[0]*b[1]<a[1]*b[0];
assert(lt(old65,sq65) && lt(sq65,unrestricted65));
assert(lt(old66,sq66) && lt(sq66,unrestricted66));
assert.equal(sq65[0]*old65[1]*343n, sq65[1]*old65[0]*376n);
assert.equal(sq66[0]*old66[1]*343n**2n, sq66[1]*old66[0]*376n**2n);
assert.equal(d65*sq65[0], sq65[1]*4n**65n);
assert.equal(d66*sq66[0], sq66[1]*4n**66n);

// Directed decimal density intervals by Machin's identity.
const R=10n**70n;
function atan(q, n) {
    let a=0n,b=0n;
    for (let i=0;i<n;i++) {
        const z=BigInt(2*i+1)*q**BigInt(2*i+1);
        const f=R/z,c=(R+z-1n)/z;
        if(i%2){a-=c;b-=f;}else{a+=f;b+=c;}
    }
    const z=BigInt(2*n+1)*q**BigInt(2*n+1),c=(R+z-1n)/z;
    return n%2 ? [a-c,b] : [a,b+c];
}
const at5=atan(5n,64),at239=atan(239n,20);
const piLo=16n*at5[0]-4n*at239[1],piHi=16n*at5[1]-4n*at239[0];
let df=1n,fact=1n;
for(let i=1n;i<=33n;i++){df*=2n*i-1n;fact*=i;}
function integerSqrt(n) {
    let lo=0n,hi=1n<<BigInt((n.toString(2).length+1)>>1);
    while(hi-lo>1n){const mid=(lo+hi)>>1n;if(mid*mid<=n)lo=mid;else hi=mid;}
    return lo;
}
function density(sq, a, b, j) {
    const factor=sq[0]*(a*10n**33n)**2n, div=sq[1]*b*b*R**(2n*j);
    const l=integerSqrt(factor*piLo**(2n*j)/div), h=integerSqrt(factor*piHi**(2n*j)/div);
    assert.equal(l,h);
    const decimal = v => {const s=v.toString();return s[0]+"."+s.slice(1)+"e-"+(34-s.length);};
    return [decimal(l),decimal(l+1n)];
}
console.log(JSON.stringify({
    height14: {chartCounts:counts, poleZeroUnsigned:seeds.length,
        translatedNormalUpToSign:translations.size, absUnscaledPairingHistogram:hist,
        largestIntegralPairing:largestIntegralNumerator/4},
    results: [
        {dimension:65, minimumSquared:16, gramDeterminant:String(d65), centerDensitySquared:sq65.map(String).join("/"),
            occupiedDensityInterval:density(sq65,2n**33n,df,32n), ratioToPreviousLattice:"sqrt(376/343)"},
        {dimension:66, minimumSquared:16, gramDeterminant:String(d66), centerDensitySquared:sq66.map(String).join("/"),
            occupiedDensityInterval:density(sq66,1n,fact,33n), ratioToPreviousLattice:"376/343"}
    ],
    unrestrictedChanged:false, pass:true
}, null, 2));
