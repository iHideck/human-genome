// figures/*.html の断片（.plotly-figure）に埋め込んだ JSON から Plotly の図を描き、
// 本文の配列（.dna）を 1 文字ずつ色分けする。

// 塩基の色: ライト（charts.py の BASE_COLORS）→ ダーク。bases.css と同じ値にする
const DARK_COLORS = {
  "#248a0f": "#1b7e2a",
  "#3681e2": "#3a81d7",
  "#e6a100": "#bd891c",
  "#f25a73": "#d13760",
};

const isDark = () => document.body.getAttribute("data-md-color-scheme") === "slate";

function themed(json) {
  if (!isDark()) return json;
  return json.replace(/#[0-9a-f]{6}/g, (hex) => DARK_COLORS[hex] ?? hex);
}

function drawFigures() {
  for (const container of document.querySelectorAll(".plotly-figure")) {
    const source = container.querySelector("script[type='application/json']");
    if (!source) continue;
    const figure = JSON.parse(themed(source.textContent));
    Plotly.react(container, figure.data, figure.layout, {
      responsive: true,
      displaylogo: false,
    });
  }
}

function colorBases(root = document) {
  for (const element of root.querySelectorAll(".dna:not([data-colored])")) {
    const fragment = document.createDocumentFragment();
    for (const letter of element.textContent.replace(/\s+/g, "")) {
      const base = document.createElement("span");
      const upper = letter.toUpperCase();
      base.className = `base base-${"ACGT".includes(upper) ? upper.toLowerCase() : "n"}`;
      if (letter !== upper) base.classList.add("soft");
      base.textContent = letter;
      fragment.append(base);
    }
    element.replaceChildren(fragment);
    element.setAttribute("data-colored", "");
  }
}

document$.subscribe(() => {
  colorBases();
  drawFigures();
});

// ライトとダークを切り替えたら、図の塩基の色を描き直す
new MutationObserver(drawFigures).observe(document.body, {
  attributes: true,
  attributeFilter: ["data-md-color-scheme"],
});
