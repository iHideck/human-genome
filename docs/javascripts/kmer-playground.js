// .kmer-playground に、配列を打つと k-mer を数える道具を作る。
// 表の行に触れると、その k-mer が配列のどこにあるかを光らせる。
function buildKmerPlayground(root) {
  root.innerHTML = `
    <label class="playground-label">配列（A・C・G・T 以外の文字は数えない）
      <textarea rows="3" spellcheck="false"></textarea>
    </label>
    <label class="playground-label">k = <output></output>
      <input type="range" min="1" max="6" value="2">
    </label>
    <div class="dna playground-sequence" data-colored></div>
    <p class="playground-summary"></p>
    <table class="playground-table"><thead><tr><th>k-mer</th><th>回数</th><th></th></tr></thead><tbody></tbody></table>`;
  const textarea = root.querySelector("textarea");
  const slider = root.querySelector("input");
  const output = root.querySelector("output");
  const sequenceView = root.querySelector(".playground-sequence");
  const summary = root.querySelector(".playground-summary");
  const body = root.querySelector("tbody");
  textarea.value = root.dataset.sequence;

  const chips = (text) =>
    [...text].map((b) => `<span class="base base-${"ACGT".includes(b) ? b.toLowerCase() : "n"}">${b}</span>`).join("");

  function highlight(seq, kmer) {
    for (const [i, cell] of [...sequenceView.children].entries()) {
      cell.classList.remove("hit");
      for (let j = Math.max(0, i - kmer.length + 1); j <= i; j++) {
        if (seq.startsWith(kmer, j)) cell.classList.add("hit");
      }
    }
  }

  function update() {
    const seq = textarea.value.toUpperCase().replace(/[^A-Z]/g, "");
    const k = Number(slider.value);
    output.textContent = k;
    sequenceView.innerHTML = chips(seq);

    const counts = new Map();
    for (let i = 0; i + k <= seq.length; i++) {
      const kmer = seq.slice(i, i + k);
      if (/^[ACGT]+$/.test(kmer)) counts.set(kmer, (counts.get(kmer) ?? 0) + 1);
    }
    const rows = [...counts].sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0]));
    const max = rows.length ? rows[0][1] : 1;
    body.innerHTML = rows
      .slice(0, 16)
      .map(
        ([kmer, n]) => `<tr data-kmer="${kmer}"><td><span class="dna-inline">${chips(kmer)}</span></td><td>${n}</td>
          <td><span class="playground-bar" style="width:${(n / max) * 100}%"></span></td></tr>`,
      )
      .join("");

    const count = (s) => [...seq.matchAll(new RegExp(`(?=${s})`, "g"))].length;
    const known = count("[ACGT]");
    const cg = count("CG");
    // kmers.py の observed_expected と同じ式: (CG の数 / 2 塩基の並びの数) / (C の割合 × G の割合)
    const pairs = count("[ACGT][ACGT]");
    const expected = known && pairs ? pairs * (count("C") / known) * (count("G") / known) : 0;
    const shown = Math.min(rows.length, 16);
    summary.textContent =
      `${4 ** k} 種類のうち ${counts.size} 種類が現れました（表は多い順に ${shown} 個）。` +
      (expected ? ` この配列の CpG の観測/期待は ${(cg / expected).toFixed(2)} です。` : "");
  }

  body.addEventListener("pointerover", (event) => {
    const row = event.target.closest("tr[data-kmer]");
    if (row) highlight(textarea.value.toUpperCase().replace(/[^A-Z]/g, ""), row.dataset.kmer);
  });
  body.addEventListener("pointerleave", () => highlight("", "-"));
  textarea.addEventListener("input", update);
  slider.addEventListener("input", update);
  update();
}

document$.subscribe(() => {
  for (const root of document.querySelectorAll(".kmer-playground:not([data-built])")) {
    root.setAttribute("data-built", "");
    buildKmerPlayground(root);
  }
});
