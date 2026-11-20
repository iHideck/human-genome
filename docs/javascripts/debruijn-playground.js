// .debruijn-playground に、配列と k から de Bruijn グラフを描く道具を作る。
// 頂点は (k-1)-mer、辺は k-mer。枝分かれのない道（ユニティグ）を、組み上がった配列として下に並べる。
const PRESETS = [
  { label: "くり返しなし", sequence: "ATGGCTTGCAATCCGTA", k: 4 },
  { label: "くり返しあり", sequence: "TACGATTCATGGATTCAGG", k: 4 },
  { label: "テロメア", sequence: "TAACCCTAACCCTAACCCTAACCC", k: 4 },
];
const SVG = "http://www.w3.org/2000/svg";

function deBruijn(seq, k) {
  const edges = new Map();
  for (let i = 0; i + k <= seq.length; i++) {
    const kmer = seq.slice(i, i + k);
    edges.set(kmer, (edges.get(kmer) ?? 0) + 1);
  }
  const nodes = new Map();
  const node = (name) => {
    if (!nodes.has(name)) nodes.set(name, { name, out: [], indegree: 0 });
    return nodes.get(name);
  };
  for (const kmer of edges.keys()) {
    const from = node(kmer.slice(0, -1));
    const to = node(kmer.slice(1));
    from.out.push(to.name);
    to.indegree += 1;
  }
  return { nodes, edges };
}

function unitigs(nodes) {
  const simple = (n) => n.indegree === 1 && n.out.length === 1;
  const used = new Set();
  const paths = [];
  const walk = (start, first) => {
    let path = start.name + first.slice(-1);
    used.add(`${start.name}>${first}`);
    let current = nodes.get(first);
    while (simple(current) && !used.has(`${current.name}>${current.out[0]}`)) {
      used.add(`${current.name}>${current.out[0]}`);
      path += current.out[0].slice(-1);
      current = nodes.get(current.out[0]);
    }
    paths.push(path);
  };
  for (const n of nodes.values()) if (!simple(n)) for (const to of n.out) walk(n, to);
  for (const n of nodes.values()) for (const to of n.out) if (!used.has(`${n.name}>${to}`)) walk(n, to);
  return paths;
}

function layout(nodes, width, height) {
  const list = [...nodes.values()];
  list.forEach((n, i) => {
    const angle = (i / list.length) * 2 * Math.PI;
    n.x = width / 2 + (width / 3) * Math.cos(angle);
    n.y = height / 2 + (height / 3) * Math.sin(angle);
  });
  const ideal = Math.min(110, Math.sqrt((width * height) / Math.max(list.length, 1)));
  for (let step = 0; step < 400; step++) {
    const cooling = 1 - step / 400;
    for (const a of list) {
      a.dx = (width / 2 - a.x) * 0.01;
      a.dy = (height / 2 - a.y) * 0.01;
      for (const b of list) {
        if (a === b) continue;
        const x = a.x - b.x, y = a.y - b.y;
        const d2 = Math.max(x * x + y * y, 1);
        a.dx += (x / d2) * ideal * ideal * 0.5;
        a.dy += (y / d2) * ideal * ideal * 0.5;
      }
    }
    for (const a of list) {
      for (const name of a.out) {
        const b = nodes.get(name);
        if (a === b) continue;
        const x = b.x - a.x, y = b.y - a.y;
        const d = Math.max(Math.hypot(x, y), 1);
        const pull = (d - ideal) * 0.1;
        a.dx += (x / d) * pull; a.dy += (y / d) * pull;
        b.dx -= (x / d) * pull; b.dy -= (y / d) * pull;
      }
    }
    for (const a of list) {
      const move = Math.hypot(a.dx, a.dy);
      const limit = 20 * cooling + 0.5;
      const scale = move > limit ? limit / move : 1;
      a.x = Math.min(width - 40, Math.max(40, a.x + a.dx * scale));
      a.y = Math.min(height - 20, Math.max(20, a.y + a.dy * scale));
    }
  }
}

function element(name, attributes = {}) {
  const el = document.createElementNS(SVG, name);
  for (const [key, value] of Object.entries(attributes)) el.setAttribute(key, value);
  return el;
}

function coloredText(text, x, y) {
  const label = element("text", { x, y, "text-anchor": "middle", "dominant-baseline": "central", class: "graph-label" });
  for (const letter of text) {
    const span = element("tspan", { class: `fill-${"ACGT".includes(letter) ? letter.toLowerCase() : "n"}` });
    span.textContent = letter;
    label.append(span);
  }
  return label;
}

function drawGraph(svg, nodes, edges) {
  const width = svg.clientWidth || 640;
  const height = 380;
  svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
  svg.replaceChildren();
  layout(nodes, width, height);
  const defs = element("defs");
  const marker = element("marker", { id: "arrow", viewBox: "0 0 10 10", refX: 10, refY: 5, markerWidth: 10, markerHeight: 10, markerUnits: "userSpaceOnUse", orient: "auto-start-reverse" });
  marker.append(element("path", { d: "M0,0 L10,5 L0,10 z", class: "graph-arrow" }));
  defs.append(marker);
  svg.append(defs);

  const radius = 6 + nodes.keys().next().value.length * 4.5;
  for (const [kmer, count] of edges) {
    const a = nodes.get(kmer.slice(0, -1));
    const b = nodes.get(kmer.slice(1));
    const title = element("title");
    title.textContent = `${kmer}（${count} 回）`;
    let path;
    if (a === b) {
      path = element("path", { d: `M${a.x - 8},${a.y - radius * 0.6} C${a.x - 40},${a.y - radius - 45} ${a.x + 40},${a.y - radius - 45} ${a.x + 8},${a.y - radius * 0.6}` });
    } else {
      const x = b.x - a.x, y = b.y - a.y, d = Math.hypot(x, y) || 1;
      const sx = a.x + (x / d) * radius, sy = a.y + (y / d) * radius;
      const ex = b.x - (x / d) * radius, ey = b.y - (y / d) * radius;
      // 逆向きの辺と重ならないよう、少し曲げる
      const mx = (sx + ex) / 2 - (y / d) * 18, my = (sy + ey) / 2 + (x / d) * 18;
      path = element("path", { d: `M${sx},${sy} Q${mx},${my} ${ex},${ey}` });
    }
    path.setAttribute("class", count > 1 ? "graph-edge repeated" : "graph-edge");
    path.setAttribute("marker-end", "url(#arrow)");
    path.append(title);
    svg.append(path);
  }
  for (const n of nodes.values()) {
    const branching = n.out.length > 1 || n.indegree > 1;
    svg.append(element("ellipse", { cx: n.x, cy: n.y, rx: radius, ry: 13, class: branching ? "graph-node branching" : "graph-node" }));
    svg.append(coloredText(n.name, n.x, n.y));
  }
}

function buildDeBruijnPlayground(root) {
  root.innerHTML = `
    <div class="playground-presets">${PRESETS.map((p, i) => `<button type="button" class="md-button" data-preset="${i}">${p.label}</button>`).join("")}</div>
    <label class="playground-label">配列（A・C・G・T だけ）<textarea rows="2" spellcheck="false"></textarea></label>
    <label class="playground-label">k = <output></output> <input type="range" min="2" max="9"></label>
    <svg class="graph" role="img" aria-label="de Bruijn グラフ"></svg>
    <p class="playground-summary"></p>
    <div class="playground-contigs"></div>`;
  const textarea = root.querySelector("textarea");
  const slider = root.querySelector("input");
  const output = root.querySelector("output");
  const svg = root.querySelector("svg");
  const summary = root.querySelector(".playground-summary");
  const contigsView = root.querySelector(".playground-contigs");
  const chips = (text) => [...text].map((b) => `<span class="base base-${b.toLowerCase()}">${b}</span>`).join("");

  function update() {
    const seq = textarea.value.toUpperCase().replace(/[^ACGT]/g, "");
    const k = Number(slider.value);
    output.textContent = k;
    if (seq.length < k) {
      svg.replaceChildren();
      summary.textContent = "配列を k より長くしてください。";
      contigsView.innerHTML = "";
      return;
    }
    const { nodes, edges } = deBruijn(seq, k);
    if (nodes.size > 80) {
      svg.replaceChildren();
      summary.textContent = `頂点が ${nodes.size} 個あり、多すぎて描けません。配列を短くしてください。`;
      contigsView.innerHTML = "";
      return;
    }
    drawGraph(svg, nodes, edges);
    const contigs = unitigs(nodes);
    const restored = contigs.length === 1 && contigs[0] === seq;
    summary.textContent =
      `頂点（${k - 1}-mer）${nodes.size} 個、辺（${k}-mer）${edges.size} 本。` +
      (restored
        ? "枝分かれがなく、元の配列が 1 本の道としてそのまま戻りました。"
        : `枝分かれ（太い枠の頂点）で道が切れ、${contigs.length} 本のコンティグに分かれました。k を大きくしてみましょう。`);
    contigsView.innerHTML = contigs.map((c) => `<div class="dna-inline">${chips(c)}</div>`).join("");
  }

  root.querySelectorAll("[data-preset]").forEach((button) =>
    button.addEventListener("click", () => {
      const preset = PRESETS[Number(button.dataset.preset)];
      textarea.value = preset.sequence;
      slider.value = preset.k;
      update();
    }),
  );
  textarea.addEventListener("input", update);
  slider.addEventListener("input", update);
  textarea.value = PRESETS[1].sequence;
  slider.value = PRESETS[1].k;
  update();
}

document$.subscribe(() => {
  for (const root of document.querySelectorAll(".debruijn-playground:not([data-built])")) {
    root.setAttribute("data-built", "");
    buildDeBruijnPlayground(root);
  }
});
