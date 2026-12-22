// Clips play only while they are on screen, and never on their own when the
// visitor asks for reduced motion.
const clips = [...document.querySelectorAll('video.clip')];
const pause = document.querySelector('.pause');
let playing = !matchMedia('(prefers-reduced-motion: reduce)').matches;
const visible = new Set();
const apply = () => {
  for (const v of clips) playing && visible.has(v) ? v.play().catch(() => {}) : v.pause();
  pause.textContent = playing ? 'Pause videos' : 'Play videos';
};
const seen = new IntersectionObserver(entries => {
  for (const e of entries) e.isIntersecting ? visible.add(e.target) : visible.delete(e.target);
  apply();
}, { threshold: 0.2 });
clips.forEach(v => seen.observe(v));
pause.addEventListener('click', () => { playing = !playing; apply(); });
apply();

document.querySelector('.copy').addEventListener('click', async e => {
  await navigator.clipboard.writeText(document.getElementById('build').textContent);
  e.target.textContent = 'Copied';
  setTimeout(() => (e.target.textContent = 'Copy'), 1600);
});

// Speed chart: everything comes from data/benchmarks.json.
const codes = [['vela', 'VelaCFD'], ['spuma', 'SPUMA'], ['openfoam', 'OpenFOAM']];
const count = n => (n >= 1e6 ? (n / 1e6).toFixed(1) + ' million' : Math.round(n / 1000) + ',000');
const secs = s => (s < 0.1 ? (s * 1000).toPrecision(3) + ' ms' : s.toFixed(2) + ' s');
const where = (code, r) => code === 'openfoam' ? (r.cores === 1 ? '1 CPU core' : r.cores + ' CPU cores') : 'one A100 GPU';

fetch('data/benchmarks.json').then(r => r.json()).then(data => {
  let flow = data.cases[0].id, cells = Math.max(...data.results.map(r => r.cells));
  const radios = (id, name, items, get, set) => {
    const box = document.getElementById(id);
    for (const [value, text] of items) {
      const label = document.createElement('label'), input = document.createElement('input'), span = document.createElement('span');
      Object.assign(input, { type: 'radio', name, value, checked: String(get()) === String(value) });
      span.textContent = text;
      input.addEventListener('change', () => { set(value); draw(); });
      label.append(input, span);
      box.append(label);
    }
  };
  const sizes = [...new Set(data.results.map(r => r.cells))].sort((a, b) => a - b);
  radios('pick-case', 'flow', data.cases.map(c => [c.id, c.name]), () => flow, v => (flow = v));
  radios('pick-cells', 'cells', sizes.map(n => [n, count(n)]), () => cells, v => (cells = v));

  function draw() {
    const has = n => data.results.some(r => r.case === flow && r.cells === n);
    if (!has(cells)) cells = sizes.filter(has).pop();
    for (const i of document.querySelectorAll('#pick-cells input')) {
      i.disabled = !has(+i.value);
      i.checked = +i.value === cells;
    }
    const r = data.results.find(x => x.case === flow && x.cells === cells);
    const kind = data.cases.find(c => c.id === flow), top = Math.max(...codes.map(([k]) => r[k]));
    const bars = document.getElementById('bars');
    if (!bars.children.length) for (const [k, name] of codes) {
      const row = document.createElement('div');
      row.className = k === 'vela' ? 'row me' : 'row';
      row.innerHTML = '<div><b></b> <span></span></div><div class="t"></div><div class="track"><i style="width:0"></i></div>';
      row.querySelector('b').textContent = name;
      bars.append(row);
    }
    codes.forEach(([k], n) => {
      const row = bars.children[n], ratio = r[k] / r.vela, t = row.querySelector('.t');
      row.querySelector('span').textContent = where(k, r);
      t.textContent = secs(r[k]);
      if (k !== 'vela') { const em = document.createElement('em'); em.textContent = ratio.toFixed(1) + '× as long'; t.append(em); }
      row.querySelector('i').style.width = (100 * r[k]) / top + '%';
    });
    bars.setAttribute('aria-label', codes.map(([k, name]) => `${name}, ${where(k, r)}: ${secs(r[k])}`).join('. '));
    document.getElementById('bars-note').textContent = `Time ${kind.unit}, shorter is better. ${kind.app}, ${r.cells.toLocaleString('en')} cells, ${data.main.date}.`;
  }
  requestAnimationFrame(draw);

  const table = document.getElementById('results');
  const line = (tag, items) => { const tr = document.createElement('tr'); for (const x of items) { const c = document.createElement(tag); c.textContent = x; tr.append(c); } return tr; };
  const head = document.createElement('thead'), body = document.createElement('tbody');
  head.append(line('th', ['Flow', 'Cells', 'VelaCFD', 'SPUMA', 'OpenFOAM', 'CPU cores']));
  for (const r of data.results) body.append(line('td', [data.cases.find(c => c.id === r.case).name, r.cells.toLocaleString('en'), secs(r.vela), secs(r.spuma), secs(r.openfoam), r.cores]));
  table.append(head, body);
  document.getElementById('method').textContent = `Measured on ${data.main.date}. GPU: ${data.main.gpu}. CPU: ${data.main.cpu}, one core per 20,000 cells up to 20. ${data.main.versions}. Times are medians, without start-up and file output.`;
});
