// figures/*.html の断片（.plotly-figure）に埋め込んだ JSON から、Plotly の図を描く
document$.subscribe(() => {
  for (const container of document.querySelectorAll(".plotly-figure")) {
    const source = container.querySelector("script[type='application/json']");
    if (!source) continue;
    const figure = JSON.parse(source.textContent);
    Plotly.newPlot(container, figure.data, figure.layout, {
      responsive: true,
      displaylogo: false,
    });
  }
});
