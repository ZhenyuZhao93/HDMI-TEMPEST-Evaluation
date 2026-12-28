const data = [
  [445.5, "H", 2.593455, 0.106240, "11101111101", 9, 18.2],
  [445.5, "C", 2.310421, 0.098852, "11001111100", 7, 36.4],
  [594.0, "H", 2.727093, 0.106460, "11001111100", 7, 36.4],
  [594.0, "C", 2.486314, 0.119793, "11101111100", 8, 27.3],
  [742.5, "H", 2.220678, 0.164790, "01000010100", 3, 72.7],
  [742.5, "C", 3.135382, 0.116956, "10100000010", 3, 72.7],
  [891.0, "H", 2.137288, 0.136777, "11110110111", 9, 18.2],
  [891.0, "C", 2.054507, 0.114573, "11111110111", 10, 9.1]
];

function checkScores(data) {
  // Columns: MHz, antenna, PSNR (dB), SSIM, 11 flags, hits, CER (%).
  const sum = x => x.reduce((a, b) => a + b, 0);
  const count = bits => sum([...bits].map(Number));
  const fixed = (x, n) => +x.toFixed(n);
  const check = ok => { if (!ok) throw Error("Check source rows"); };
  const groups = {H: [0,0,0], C: [0,0,0]};
  const pairs = [], both = [0,0,0,0], pos = Array(11).fill(0);
  const carriers = [445.5, 594, 742.5, 891];
  check(data.length === 8);
  for (const [f,a,p,s,b,k,e] of data) {
    check(/^[01]{11}$/.test(b) && count(b) === k);
    check(fixed(100*(11-k)/11,1) === e);
    const g = [b.slice(0,4), b.slice(4,9), b.slice(9)];
    g.forEach((v,j) => groups[a][j] += count(v));
  }
  for (const [i,f] of carriers.entries()) {
    const h = data[2*i], c = data[2*i+1];
    check(h[0]===f && c[0]===f && h[1]==="H" && c[1]==="C");
    const hits = [0,0,0,0];
    for (let j=0; j<11; j++) {
      const u = +h[4][j], v = +c[4][j];
      hits[3 - 2*u - v]++;
      pos[j] += u - v;
    }
    hits.forEach((n,j) => both[j] += n);
    const d = [c[2]-h[2], c[3]-h[3], 100*(h[5]-c[5])/11];
    pairs.push({MHz:f, hits, d});
  }
  const mean = rows => [0,1,2].map(j =>
    sum(rows.map(r => r.d[j])) / rows.length);
  const fmt = d => d.map((v,j) => fixed(v,[3,4,2][j]));
  const byCarrier = pairs.map(r => [r.MHz,...r.hits,...fmt(r.d)]);
  const excluding = pairs.map(r =>
    [r.MHz,...fmt(mean(pairs.filter(t => t!==r)))]);
  const excludingTarget = pos.map(n => 100*(sum(pos)-n)/40);
  return {groups, byCarrier, both, mean:fmt(mean(pairs)),
          excluding, excludingTarget};
}

console.log(JSON.stringify(checkScores(data), null, 2));