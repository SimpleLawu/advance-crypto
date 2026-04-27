function elementText(element) {
  return `${element.value} (${element.polynomial})`;
}

function setLoading(isLoading) {
  const button = document.querySelector("#run");
  button.disabled = isLoading;
  button.textContent = isLoading ? "修复中..." : "运行修复";
}

async function fetchRepair(message, erasedIndex) {
  const params = new URLSearchParams({
    message,
    erase: String(erasedIndex),
  });
  const response = await fetch(`/api/repair?${params.toString()}`);
  const payload = await response.json();
  if (!response.ok) {
    throw new Error(payload.error || "后端修复接口调用失败。");
  }
  return payload;
}

function renderResult(result) {
  const erasedIndex = result.erasedIndex;

  document.querySelector("#nodes").innerHTML = result.codeword.map((node) => `
    <div class="node ${node.erased ? "erased" : ""}">
      <strong>node[${node.index}] · x=${node.x}</strong>
      <div>${elementText(node.symbol)}</div>
      <div class="poly">${node.erased ? "模拟丢失，需要修复" : "幸存节点"}</div>
    </div>
  `).join("");

  document.querySelector("#summary").innerHTML = `
    <div class="metric">丢失节点原始值 <b>${elementText(result.repairs.original)}</b></div>
    <div class="metric">普通插值修复 <b>${elementText(result.repairs.naive)}</b></div>
    <div class="metric">Trace 修复 <b>${elementText(result.repairs.trace)}</b></div>
    <div class="metric">带宽对比 <b>${result.bandwidth.naiveBits} bits vs ${result.bandwidth.traceBits} bits</b></div>
  `;

  document.querySelector("#traces").innerHTML = result.traces.map((trace) => `
    <div class="trace">
      <strong>helper node[${trace.helperIndex}]</strong>
      sends Tr(f(a)/(a-a*)) = ${trace.bit}
    </div>
  `).join("");

  document.querySelector("#dual").innerHTML = result.dualBasis.map((item) => `
    <div class="dual">
      <strong>component[${item.index}] = ${item.component}</strong>
      dual_basis[${item.index}] = ${elementText(item.basis)}
    </div>
  `).join("");

  document.querySelector("#erased").value = String(erasedIndex);
}

async function render() {
  const error = document.querySelector("#error");
  error.hidden = true;
  setLoading(true);

  try {
    const message = document.querySelector("#message").value;
    const erasedIndex = Number.parseInt(document.querySelector("#erased").value, 10);
    const result = await fetchRepair(message, erasedIndex);
    renderResult(result);
  } catch (err) {
    error.textContent = err.message;
    error.hidden = false;
  } finally {
    setLoading(false);
  }
}

document.querySelector("#run").addEventListener("click", render);
document.querySelector("#message").addEventListener("keydown", (event) => {
  if (event.key === "Enter") {
    render();
  }
});
render();
