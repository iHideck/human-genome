// .alignment-playground に、2 本の配列の得点の表（動的計画法）を作る道具を作る。
// 道筋のマスを光らせ、マスに触れると、その値を 3 つの候補からどう選んだかを出す。
function fillTable(a, b, s, local) {
  const score = Array.from({ length: a.length + 1 }, () => new Array(b.length + 1).fill(0));
  if (!local) {
    for (let i = 0; i <= a.length; i++) score[i][0] = i * s.gap;
    for (let j = 0; j <= b.length; j++) score[0][j] = j * s.gap;
  }
  let best = [0, 0, 0];
  for (let i = 1; i <= a.length; i++) {
    for (let j = 1; j <= b.length; j++) {
      const diagonal = score[i - 1][j - 1] + (a[i - 1] === b[j - 1] ? s.match : s.mismatch);
      let value = Math.max(diagonal, score[i - 1][j] + s.gap, score[i][j - 1] + s.gap);
      if (local) value = Math.max(value, 0);
      score[i][j] = value;
      if (local && value > best[0]) best = [value, i, j];
    }
  }
  return { score, end: local ? [best[1], best[2]] : [a.length, b.length] };
}

function traceback(a, b, s, local, score, [i, j]) {
  const path = new Set([`${i},${j}`]);
  let top = "", bottom = "";
  while (i > 0 || j > 0) {
    if (local && score[i][j] === 0) break;
    if (i > 0 && j > 0 && score[i][j] === score[i - 1][j - 1] + (a[i - 1] === b[j - 1] ? s.match : s.mismatch)) {
      top = a[--i] + top; bottom = b[--j] + bottom;
    } else if (i > 0 && score[i][j] === score[i - 1][j] + s.gap) {
      top = a[--i] + top; bottom = "-" + bottom;
    } else {
      top = "-" + top; bottom = b[--j] + bottom;
    }
    path.add(`${i},${j}`);
  }
  return { path, top, bottom };
}

function buildAlignmentPlayground(root) {
  root.innerHTML = `
    <div class="alignment-inputs">
      <label class="playground-label">配列 1（縦）<input type="text" name="a" maxlength="16" spellcheck="false"></label>
      <label class="playground-label">配列 2（横）<input type="text" name="b" maxlength="16" spellcheck="false"></label>
      <label class="playground-label">一致 <input type="number" name="match" value="1"></label>
      <label class="playground-label">不一致 <input type="number" name="mismatch" value="-1"></label>
      <label class="playground-label">ギャップ <input type="number" name="gap" value="-2"></label>
      <label class="playground-label">並べ方
        <select name="mode"><option value="global">全体（Needleman-Wunsch）</option><option value="local">局所（Smith-Waterman）</option></select>
      </label>
    </div>
    <div class="dp-scroll"><table class="dp-table"></table></div>
    <p class="playground-summary dp-explain">マスに触れると、その値の求め方が出ます。</p>
    <div class="alignment"></div>`;
  const field = (name) => root.querySelector(`[name="${name}"]`);
  field("a").value = root.dataset.a;
  field("b").value = root.dataset.b;
  const table = root.querySelector("table");
  const explain = root.querySelector(".dp-explain");
  const result = root.querySelector(".alignment");
  const chip = (x, extra = "") => `<span class="base base-${"ACGT".includes(x) ? x.toLowerCase() : "gap"}${extra}">${x}</span>`;
  let state = null;

  function update() {
    const a = field("a").value.toUpperCase().replace(/[^ACGT]/g, "");
    const b = field("b").value.toUpperCase().replace(/[^ACGT]/g, "");
    const s = { match: Number(field("match").value), mismatch: Number(field("mismatch").value), gap: Number(field("gap").value) };
    const local = field("mode").value === "local";
    const { score, end } = fillTable(a, b, s, local);
    const { path, top, bottom } = traceback(a, b, s, local, score, end);
    state = { a, b, s, local, score };
    const values = score.flat();
    const lo = Math.min(...values), hi = Math.max(...values);
    let html = `<tr><th></th><th></th>${[...b].map((x) => `<th>${chip(x)}</th>`).join("")}</tr>`;
    for (let i = 0; i <= a.length; i++) {
      html += `<tr><th>${i ? chip(a[i - 1]) : ""}</th>`;
      for (let j = 0; j <= b.length; j++) {
        const t = hi === lo ? 0 : (score[i][j] - lo) / (hi - lo);
        html += `<td data-i="${i}" data-j="${j}" class="${path.has(`${i},${j}`) ? "on-path" : ""}" style="--t:${t.toFixed(2)}">${score[i][j]}</td>`;
      }
      html += "</tr>";
    }
    table.innerHTML = html;
    const same = [...top].map((x, k) => x === bottom[k]);
    result.innerHTML = `<div class="alignment-block">
      <div class="alignment-row">${[...top].map((x, k) => chip(x, same[k] ? "" : " diff")).join("")}</div>
      <div class="alignment-row marks">${same.map((v) => `<span>${v ? "|" : " "}</span>`).join("")}</div>
      <div class="alignment-row">${[...bottom].map((x, k) => chip(x, same[k] ? "" : " diff")).join("")}</div></div>
      <p class="playground-summary">得点 ${score[end[0]][end[1]]}（光っているマスが、右下${local ? "ではなく最大のマス" : ""}からたどった道筋）</p>`;
  }

  table.addEventListener("pointerover", (event) => {
    const cell = event.target.closest("td");
    if (!cell || !state) return;
    const i = Number(cell.dataset.i), j = Number(cell.dataset.j);
    const { a, b, s, local, score } = state;
    if (i === 0 || j === 0) {
      explain.textContent = local ? "端のマスは 0 から始めます。" : `端のマスは、ギャップを ${i + j} 個続けた得点です（${i + j} × ${s.gap}）。`;
      return;
    }
    const same = a[i - 1] === b[j - 1];
    const options = [
      `斜め ${score[i - 1][j - 1]} + ${same ? `一致 ${s.match}` : `不一致 ${s.mismatch}`} = ${score[i - 1][j - 1] + (same ? s.match : s.mismatch)}`,
      `上 ${score[i - 1][j]} + ギャップ ${s.gap} = ${score[i - 1][j] + s.gap}`,
      `左 ${score[i][j - 1]} + ギャップ ${s.gap} = ${score[i][j - 1] + s.gap}`,
    ];
    explain.textContent = `${a[i - 1]} と ${b[j - 1]}: ${options.join("、")}${local ? "、0" : ""} のうち最大の ${score[i][j]}`;
  });
  root.querySelectorAll("input, select").forEach((el) => el.addEventListener("input", update));
  update();
}

document$.subscribe(() => {
  for (const root of document.querySelectorAll(".alignment-playground:not([data-built])")) {
    root.setAttribute("data-built", "");
    buildAlignmentPlayground(root);
  }
});
