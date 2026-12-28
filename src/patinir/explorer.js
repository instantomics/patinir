// All edits are projections of the original coordinates and measured values.
// Never rescale a signal or a motif based on the subset that happens to be visible.
(() => {
  const full = { ...D };
  const genes = [...new Set(full.genes)];
  const layers = [
    ...svg.querySelectorAll("g[data-y],g[data-panel],g[data-axis],g[data-tss],g[data-element]"),
  ];
  const geneNodes = layers.filter((g) => g.hasAttribute("data-gene"));
  const names = new Map(genes.map((name, i) => [name, i]));
  const picker = $("scaleChoice");
  if (full.modes.length > 1) {
    full.modes.forEach((v, i) => picker.add(new Option(v, String(i))));
    picker.hidden = $("scaleHelp").hidden = false;
    picker.onchange = () => update();
  }
  const keys = new Map();
  const buttons = new Map();
  const ns = svg.namespaceURI;
  const pinSet = new Set();
  const tabs = [...$("editor").querySelectorAll("[data-tab]")];
  function tab(name) {
    for (const btn of tabs) {
      $(btn.dataset.tab).hidden = btn.dataset.tab !== name;
      btn.setAttribute("aria-pressed", String(btn.dataset.tab === name));
    }
  }
  for (const btn of tabs) btn.onclick = () => tab(btn.dataset.tab);
  tab("elements");
  function node(parent, tag, text = "") {
    const child = document.createElement(tag);
    child.textContent = text;
    parent.append(child);
    return child;
  }
  function check(section, id, name, hint) {
    const row = node($(section), "div");
    row.className = "item";
    const label = node(row, "label");
    const box = node(label, "input");
    box.type = "checkbox";
    box.checked = true;
    box.dataset.key = id;
    keys.set(id, box);
    node(label, "span", name);
    if (hint) node(label, "small", hint);
    box.onchange = () => update();
    return row;
  }
  function action(section, caption, run) {
    let actions = $(section).querySelector(".actions");
    if (!actions) {
      actions = node($(section), "div");
      actions.className = "actions";
    }
    node(actions, "button", caption).onclick = () => {
      run();
      update();
    };
  }
  function setGroup(section, checked) {
    for (const box of $(section).querySelectorAll("input")) box.checked = checked;
  }
  action("elements", "Show all", () => setGroup("elements", true));
  action("tracks", "Show all", () => setGroup("tracks", true));
  action("genes", "Show all", () => setGroup("genes", true));
  action("genes", "Pinned only", () => {
    for (const name of genes) keys.get("gene" + names.get(name)).checked = pinSet.has(name);
  });
  for (const [i, q] of full.details.entries()) {
    const item = check("elements", "element" + i, q.id, q.reg.label);
    const only = node(item, "button", "Only");
    only.setAttribute("aria-label", "Show only " + q.id);
    only.onclick = () => {
      setGroup("elements", false);
      keys.get("element" + i).checked = true;
      update();
    };
  }
  const trackGroups = [
    ["Overview", ["links"]],
    ["Signals", ["track"]],
    ["Conservation", ["conservation", "scores"]],
    ["Motif positions", ["site"]],
    ["Cut profiles", ["cuts"]],
    ["Sequence logos", ["logo"]],
  ];
  for (const [name, prefixes] of trackGroups) {
    const bands = full.bands.filter(([id]) => prefixes.some((p) => id.startsWith(p)));
    if (!bands.length) continue;
    node($("tracks"), "h4", name);
    for (const [id, title] of bands) check("tracks", id, title);
  }
  node($("tracks"), "h4", "Guides");
  check("tracks", "bases", "Reference sequence");
  check("tracks", "fans", "Zoom fans");
  if (svg.querySelector("[data-tss]")) check("tracks", "tss", "Transcription start");
  for (const name of genes) {
    const row = check("genes", "gene" + names.get(name), name);
    const pin = node(row, "button");
    pin.setAttribute("aria-label", "Pin " + name);
    pin.onclick = () => {
      if (pinSet.has(name)) pinSet.delete(name);
      else {
        pinSet.add(name);
        keys.get("gene" + names.get(name)).checked = true;
      }
      update();
    };
    buttons.set(name, pin);
  }
  const on = (id) => keys.get(id)?.checked !== false;
  const enabled = (i) => on("element" + i);
  const oldTop = full.rows[1][0],
    oldBottom = full.rows[1][1];
  const hasProfiles = !!full.profiles;

  for (const g of geneNodes) {
    const name = full.genes[g.dataset.gene];
    const title = document.createElementNS(ns, "title");
    title.textContent = name;
    g.prepend(title);
  }

  // Pack pins first. Use existing free space for other genes and at most
  // one additional context row. Only conflicting context labels are omitted.
  function packGenes(panels) {
    const occupied = new Map();
    const priority = (g) => Number(pinSet.has(full.genes[g.dataset.gene]));
    let overview = 0,
      detail = 0;
    for (const g of [...geneNodes].sort((a, b) => priority(b) - priority(a))) {
      const { gene, panel } = g.dataset,
        name = full.genes[gene],
        pin = pinSet.has(name);
      const region = panel === undefined ? "overview" : panel;
      if (!on("gene" + names.get(name)) || (panel !== undefined && !panels.has(+panel))) {
        g.style.display = "none";
        continue;
      }
      g.style.display = "";
      const text = g.querySelector("text");
      if (text) {
        text.style.display = "";
        text.style.fontWeight = pin ? "700" : "400";
      }
      const box = g.getBBox(),
        a = box.x - 6,
        b = box.x + box.width + 6;
      if (!occupied.has(region)) occupied.set(region, { rows: [], pins: 0 });
      const set = occupied.get(region);
      let lane = set.rows.findIndex((row) => row.every(([l, r]) => a >= r || b <= l));
      let overlap = false;
      if (lane === -1) {
        if (!pin && set.rows.length > set.pins) {
          lane = set.pins;
          overlap = true;
        } else {
          lane = set.rows.length;
          set.rows.push([]);
        }
      }
      if (pin) set.pins = set.rows.length;
      set.rows[lane].push([a, b]);
      if (overlap && text) text.style.display = "none";
      const inPanel = panel !== undefined;
      const y = (inPanel ? oldTop + 64 : 42) + lane * (inPanel ? 39 : 37);
      g.dataset.to = y;
      g.style.opacity = overlap ? ".58" : "1";
      for (const shape of g.querySelectorAll("path,rect,text")) {
        const attr = shape.tagName === "path" ? "stroke" : "fill";
        shape.setAttribute(attr, pin ? "#192e40" : overlap ? "#97a9b5" : "#677d8c");
      }
      if (inPanel) detail = Math.max(detail, y + (text && !overlap ? 17 : 0));
      else overview = Math.max(overview, lane + 1);
    }
    return [(overview - full.overviewLanes) * 37, (detail || oldTop + 48) - full.geneBottom];
  }
  // Both boundaries follow the cubic used for tracing and hit testing.
  function reshapeFan(g, a, b, y, c, d, y2) {
    const h = (y + y2) / 2,
      [fill, left, right] = g.querySelectorAll("path");
    const edge = (x, v) => "M" + x + " " + y + "C" + x + " " + h + " " + v + " " + h + " " + v + " " + y2;
    left.setAttribute("d", edge(a, c));
    right.setAttribute("d", edge(b, d));
    fill.setAttribute(
      "d",
      edge(a, c) + "L" + d + " " + y2 + "C" + d + " " + h + " " + b + " " + h + " " + b + " " + y + "Z",
    );
  }
  function reflow() {
    for (const group of svg.querySelectorAll("g[data-variant]"))
      group.style.display = group.dataset.variant === picker.value ? "" : "none";
    const detailMap = new Map(),
      panelMap = new Map(),
      axes = new Map();
    const keep = full.details.map((q, i) => ({ ...q, index: i })).filter((q) => enabled(q.index));
    const visible = full.peaks
      .map((r, j) => ({ ...r, index: j }))
      .filter(
        (r) => !full.details.some((q) => q.panel === r.index) || keep.some((q) => q.panel === r.index),
      );
    const block = (j) => full.blocks.findLast((b) => b <= j);
    const countBlocks = new Set(visible.map((r) => block(r.index))).size;
    const available = D.right - D.left - D.panelsGap * (visible.length - 1) - D.axisGap * (countBlocks - 1);
    const span = visible.reduce((s, r) => s + r.b - r.a, 0);
    const step = available / span;
    let x = D.left;
    for (const r of visible) {
      const key = block(r.index);
      if (!axes.has(key)) {
        if (axes.size) x += D.axisGap;
        axes.set(key, x);
      }
      r.x = x;
      r.x2 = x + (r.b - r.a) * step;
      x = r.x2 + D.panelsGap;
      panelMap.set(r.index, r);
    }
    const cutRows = (full.profiles || []).map((_, i) => i).filter((i) => on("cuts" + i));
    const cuts = cutRows.length > 0;
    D.profiles = cuts ? cutRows.map((i) => full.profiles[i]) : null;
    D.showScore = on("scores") || on("conservation");
    const fw = (D.right - D.left - 14 * (keep.length - 1)) / keep.length;
    const first = full.details[0],
      last = full.details.at(-1);
    const total = keep.reduce((n, q) => n + q.dx2 - q.dx, 0);
    const space = (last.dx2 - first.dx - total) / Math.max(1, keep.length - 1);
    x = first.dx + (keep.length === 1 ? space / 2 : 0);
    keep.forEach((q, i) => {
      q.panel = visible.indexOf(panelMap.get(q.panel));
      if (cuts) {
        q.x = D.left + i * (fw + 14);
        q.x2 = q.x + fw;
        if (q.counts) q.counts = cutRows.flatMap((k) => [q.counts[2 * k], q.counts[2 * k + 1]]);
      }
      const w = q.dx2 - q.dx;
      q.dx = x;
      q.dx2 = x + w;
      x = q.dx2 + space;
      detailMap.set(q.index, q);
    });
    D.peaks = visible;
    D.details = keep;
    const [above, below] = packGenes(panelMap);
    const hidden = full.bands.filter(([id]) => !on(id));
    const move = (y) =>
      y +
      (y > 20 ? above : 0) +
      (y > full.geneBottom ? below : 0) -
      hidden.reduce((s, [, , start, h]) => s + (y > start ? h : 0), 0) -
      (!on("bases") && y > full.rows.at(-1)[0] + 39 ? 21 : 0) -
      (hasProfiles && !cuts && y >= full.rows.at(-1)[0] ? 69 : 0);
    rows = full.rows.map(([a, b]) => [move(a), move(b)]);
    if (hasProfiles && !cuts) rows.splice(2, 1);
    D.rows = rows;
    levels = levelsForView();
    D.mask = [move(full.mask[0]), move(full.mask[0] + full.mask[1]) - move(full.mask[0])];
    D.height = move(full.height);
    svg.setAttribute("height", D.height);
    svg.setAttribute("viewBox", "0 0 " + D.width + " " + D.height);
    svg.querySelector(":scope > rect").setAttribute("height", D.height);
    const top = rows[1][0],
      bottom = rows[1][1],
      bar = rows[0][1];
    const factor = (step * (full.peaks[0].b - full.peaks[0].a)) / (full.peaks[0].x2 - full.peaks[0].x);
    const hit = (x, y, w, h, q) => D.hits.push([x - w / 2, y - h / 2, x + w / 2, y + h / 2, centre(q)]);
    D.hits = [];
    for (const q of keep) {
      hit(at(visible[q.panel], (q.reg.a + q.reg.b) / 2), top + 20, 50, 37, q);
      if (cuts) hit((q.x + q.x2) / 2, rows[2][0] + 14, 48, 26, q);
      hit((q.dx + q.dx2) / 2, rows.at(-1)[0] + 12, 48, 22, q);
    }
    if (on("links"))
      for (const [l, t, r, b, p] of full.hits) {
        if (b < full.rows[0][1] - 38 && keep.some((q) => centre(q) === p))
          D.hits.push([l, t + above, r, b + above, p]);
      }
    for (const g of layers) {
      const z = g.dataset;
      const show =
        (z.track !== "profiles" || cuts) &&
        on(z.track) &&
        (z.element === undefined || enabled(z.element)) &&
        (z.gene === undefined || on("gene" + names.get(full.genes[z.gene]))) &&
        (z.cap === undefined || panelMap.has(+z.cap)) &&
        (z.panel === undefined || panelMap.has(+z.panel)) &&
        (z.axis === undefined || axes.has(+z.axis)) &&
        (z.cuts === undefined || (cuts && detailMap.has(+z.cuts))) &&
        (z.dna === undefined || detailMap.has(+z.dna)) &&
        (z.bases === undefined || on("bases")) &&
        (z.tss === undefined || on("tss")) &&
        (!z.fan ||
          (on("fans") &&
            (z.fan === "panel"
              ? panelMap.has(+z.index)
              : detailMap.has(+z.index) && (z.fan !== "cuts" || cuts))));
      g.style.display = show ? "" : "none";
      if (!show) continue;
      if (z.fan) {
        if (z.fan === "panel") {
          const r = panelMap.get(+z.index);
          reshapeFan(g, at(root, r.a), at(root, r.b), bar, r.x, r.x2, top);
        } else {
          const q = detailMap.get(+z.index),
            r = visible[q.panel];
          if (z.fan === "cuts") reshapeFan(g, at(r, q.a), at(r, q.b), bottom, q.x, q.x2, rows[2][0]);
          else
            reshapeFan(
              g,
              at(cuts ? q : r, q.lo),
              at(cuts ? q : r, q.hi),
              rows.at(-2)[1],
              q.dx,
              q.dx2,
              rows.at(-1)[0],
            );
        }
        continue;
      }
      if (z.tss) {
        const x = at(root, 0),
          r = visible.find((p) => inside(p, 0));
        let path = "M" + x + " 22 V" + bar;
        const dots = g.querySelectorAll("circle");
        for (const dot of dots) dot.style.display = "none";
        for (const gene of geneNodes) {
          if (full.genes[gene.dataset.gene] !== full.focus || gene.style.display === "none") continue;
          if (gene.dataset.panel === undefined) {
            dots[dots.length - 1].style.display = "";
            dots[dots.length - 1].setAttribute("cy", gene.dataset.to);
          } else if (r && +gene.dataset.panel === r.index && dots.length > 1) {
            dots[0].style.display = "";
            dots[0].setAttribute("cx", at(r, 0));
            dots[0].setAttribute("cy", Number(gene.dataset.to) + top - oldTop);
          }
        }
        if (r) {
          const xx = at(r, 0),
            mid = (bar + top) / 2;
          path += "C" + x + " " + mid + " " + xx + " " + mid + " " + xx + " " + top + " V" + (bottom - 4);
        }
        for (const p of g.querySelectorAll("path")) p.setAttribute("d", path);
        continue;
      }
      let dx = 0,
        dy = z.y !== undefined ? move(+z.y) - z.y : 0,
        sx = 1;
      if (z.cap !== undefined) {
        const label = g.querySelector("text");
        if (label) {
          const members = keep.filter((q) => visible[q.panel].index === +z.cap);
          const all = full.details.filter((q) => q.panel === +z.cap);
          label.textContent =
            members.length === all.length && members.length > 1
              ? members[0].id + "–" + members.at(-1).id
              : members.map((q) => q.id).join(",");
          if (members.length === 1) hit(+label.getAttribute("x"), bar - 24, 30, 26, members[0]);
        }
      }
      if (z.gene !== undefined) dy = +z.to - z.y + (z.panel === undefined ? 0 : top - oldTop);
      if (z.panel !== undefined) {
        sx = factor;
        dx = panelMap.get(+z.panel).x - full.peaks[z.panel].x * sx;
        if (z.source) {
          const q = detailMap.get(+z.element);
          const source = full.peaks[z.panel];
          const strip = g.querySelector("rect");
          const a = at(source, cuts ? q.a : q.lo),
            b = at(source, cuts ? q.b : q.hi);
          strip.setAttribute("x", a);
          strip.setAttribute("width", b - a);
          const marker = g.querySelector("path");
          if (marker) {
            const hiddenSites = hidden.filter(([id]) => id.startsWith("site")).length;
            const y =
              oldBottom -
              18 -
              16 * (full.bands.filter(([id]) => id.startsWith("site")).length - hiddenSites);
            const centreX = (a + b) / 2;
            marker.style.display = y === oldBottom - 18 ? "none" : "";
            marker.setAttribute("d", "M" + centreX + " " + y + "V" + (oldBottom - 3));
          }
        }
      }
      if (z.axis !== undefined) dx = axes.get(+z.axis) - full.peaks[z.axis].x;
      if (z.cuts !== undefined) {
        const q = detailMap.get(+z.cuts),
          old = full.details[z.cuts];
        sx = fw / (old.x2 - old.x);
        dx = q.x - old.x * sx;
      }
      if (z.dna !== undefined) dx = detailMap.get(+z.dna).dx - full.details[z.dna].dx;
      if (z.scale !== undefined) {
        const exponent = 10 ** Math.floor(Math.log10(30 / step));
        const scale = Math.max(
          1,
          [1, 2, 5, 10].map((v) => v * exponent).find((v) => v * step >= 30),
        );
        const b = 11 + step * scale;
        const lines = g.querySelectorAll("path"),
          label = g.querySelector("text");
        lines[0].setAttribute("d", "M11 " + (oldTop + 61) + "H" + b);
        lines[2].setAttribute("d", "M" + b + " " + (oldTop + 57) + "V" + (oldTop + 65));
        label.setAttribute("x", b + 9);
        label.textContent = scale + " bp";
      }
      g.setAttribute("transform", "translate(" + dx + " " + dy + ") scale(" + sx + " 1)");
      if (z.panel !== undefined || z.cuts !== undefined) {
        for (const path of g.querySelectorAll("path[stroke]"))
          path.setAttribute("vector-effect", "non-scaling-stroke");
        if (z.gene !== undefined) {
          const arrow = g.querySelector("path[d*='h']");
          if (arrow) {
            const x = Number(arrow.getAttribute("d").split(" ")[0].slice(1));
            arrow.setAttribute(
              "transform",
              "translate(" + x + " 0) scale(" + 1 / sx + " 1) translate(" + -x + " 0)",
            );
          }
        }
        for (const t of g.querySelectorAll("text")) {
          const x = +t.getAttribute("x");
          t.setAttribute(
            "transform",
            "translate(" + x + " 0) scale(" + 1 / sx + " 1) translate(" + -x + " 0)",
          );
        }
      }
    }
    $("choose").options.length = 1;
    for (const q of keep) $("choose").add(new Option(q.id + "   " + q.reg.label, q.id));
    if (selected && full.details.some((q) => inside(q, selected.end) && !enabled(full.details.indexOf(q))))
      selected = null;
    hover = drag = null;
    maskText();
    render();
  }

  function update(given = false) {
    const visible = full.details.filter((q, i) => enabled(i));
    for (const [i] of full.details.entries())
      keys.get("element" + i).disabled = visible.length === 1 && enabled(i);
    for (const [name, btn] of buttons) {
      const pinned = pinSet.has(name);
      btn.setAttribute("aria-pressed", String(pinned));
      btn.textContent = pinned ? "Pinned" : "Pin";
    }
    reflow();
    const state = {
      scale: picker.value,
      hidden: [...keys]
        .filter(([, box]) => !box.checked)
        .map(([id]) => id)
        .join(","),
      pinned: JSON.stringify([...pinSet]),
    };
    window.dispatchEvent(new CustomEvent("patinir-change", { detail: { state, given } }));
  }
  function restore(state = {}) {
    picker.selectedIndex = clamp(parseInt(state.scale, 10) || 0, 0, Math.max(0, full.modes.length - 1));
    const hidden = String(state.hidden || "").split(",");
    for (const [id, box] of keys) box.checked = !hidden.includes(id);
    if (!full.details.some((_, i) => enabled(i))) keys.get("element0").checked = true;
    let pins = full.pinned;
    try {
      const parsed = JSON.parse(state.pinned);
      if (Array.isArray(parsed)) pins = parsed;
    } catch {}
    pinSet.clear();
    for (const name of pins) if (names.has(name)) pinSet.add(name);
  }
  $("reset").onclick = () => {
    restore();
    update();
  };
  window.addEventListener("patinir-restore", (e) => {
    restore(e.detail || {});
    update(true);
  });
  restore();
  document.fonts.ready.then(() => update(true));
})();
