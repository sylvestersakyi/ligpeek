(() => {
  "use strict";
  const m = JSON.parse(document.getElementById("manifest").textContent);
  const el = (id) => document.getElementById(id),
    ns = "http://www.w3.org/2000/svg";
  const kinds = {
    "hydrogen-bond": { name: "Hydrogen bond", color: "#2653ae", dash: "8 4" },
    hydrophobic: { name: "Hydrophobic", color: "#a95713", dash: "1 5" },
    "salt-bridge": { name: "Salt bridge", color: "#bb403e", dash: "11 3 2 3" },
    "pi-stacking": { name: "π-stacking", color: "#84448b", dash: "" },
  };
  const visible = new Set(m.view?.families ?? Object.keys(kinds));
  let style = m.view?.style ?? "ball-stick";
  const shortRules = {
    HBAcceptor: "Ligand acceptor",
    HBDonor: "Ligand donor",
    Hydrophobic: "Hydrophobic atom pair",
    Cationic: "Ligand cation",
    Anionic: "Ligand anion",
    FaceToFace: "Face-to-face",
    EdgeToFace: "Edge-to-face",
  };
  function svg(tag, attrs = {}) {
    const e = document.createElementNS(ns, tag);
    for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
    return e;
  }
  function html(tag, txt, cls) {
    const e = document.createElement(tag);
    if (txt !== undefined) e.textContent = txt;
    if (cls) e.className = cls;
    return e;
  }
  function swatch(family) {
    const k = kinds[family],
      e = svg("svg", { viewBox: "0 0 26 10", "aria-hidden": "true" });
    e.append(
      svg("line", {
        x1: 1,
        x2: 25,
        y1: 5,
        y2: 5,
        stroke: k.color,
        "stroke-width": 2.5,
        "stroke-linecap": "round",
        "stroke-dasharray": k.dash,
      }),
    );
    return e;
  }
  function resName(rid) {
    const r = m.residues[rid];
    return r.name[0] + r.name.slice(1).toLowerCase() + r.number + r.icode;
  }
  function partnerName(c) {
    const r = m.residues[c.residue];
    return (
      [r.chain || r.segid, resName(c.residue)].filter(Boolean).join(" / ") + " · " + c.receptorNames
    );
  }
  function anchorName(c) {
    return (c.family === "pi-stacking" ? "Ring " : "Atom ") + c.anchors.join(", ");
  }
  function matchesAtom(c, n) {
    return n === null || c.anchors.includes(n) || c.hydrogen === n;
  }
  function formatTime(t) {
    if (t === null) return "Unavailable";
    return Math.abs(t) >= 1000 ? +(t / 1000).toFixed(6) + " ns" : +t.toFixed(5) + " ps";
  }
  function positionLabel(i) {
    const f = m.frames[i];
    return f[1] === null ? "Frame " + f[0] : formatTime(f[1]);
  }
  function axisLabel(i) {
    return timeAxis ? positionLabel(i) : "Frame " + m.frames[i][0];
  }
  function lower(array, value, key = (x) => x) {
    let a = 0,
      b = array.length;
    while (a < b) {
      const j = (a + b) >> 1;
      if (key(array[j]) < value) a = j + 1;
      else b = j;
    }
    return a;
  }
  const s = {
    pos: -1,
    wanted: 0,
    begin: 0,
    end: m.frames.length - 1,
    atom: null,
    contact: null,
    rows: [],
    playing: false,
  };
  let timeAxis = false,
    revision = 0,
    done = -1,
    busy = false,
    timer = null,
    pocket = null,
    axisValues = [],
    changes = [],
    currentTracks = [];
  const byAtom = new Map(m.sites.filter((a) => a.sdf !== null).map((a) => [a.sdf, a]));
  const nodes = new Map(),
    labels = new Map(),
    segments = new Map(),
    contactPaths = [];
  const cache = new Map(),
    waiting = new Map();
  window.LigPeekChunk = (id, data) => {
    const req = waiting.get(id);
    if (!req) return;
    try {
      const bytes = Uint8Array.from(atob(data.xyz), (c) => c.charCodeAt(0));
      if (
        data.rows.length !== Math.min(m.chunkSize, m.frames.length - id * m.chunkSize) ||
        bytes.length !== data.rows.length * m.sites.length * 12
      )
        throw new Error("Incomplete coordinate chunk " + id);
      const entry = { xyz: new Float32Array(bytes.buffer), rows: data.rows, secondary: data.secondary };
      cache.set(id, entry);
      while (cache.size > 3) cache.delete(cache.keys().next().value);
      req.resolve(entry);
    } catch (e) {
      req.reject(e);
    }
    waiting.delete(id);
  };
  function chunk(id) {
    if (cache.has(id)) {
      const v = cache.get(id);
      cache.delete(id);
      cache.set(id, v);
      return Promise.resolve(v);
    }
    if (waiting.has(id)) return waiting.get(id).promise;
    const script = document.createElement("script");
    let resolve, reject;
    const promise = new Promise((yes, no) => {
      resolve = yes;
      reject = no;
    });
    waiting.set(id, { promise, resolve, reject });
    const embedded = el("chunk-" + id);
    if (embedded) {
      try { window.LigPeekChunk(id, JSON.parse(embedded.textContent)); }
      catch (e) { waiting.delete(id); reject(e); }
      return promise;
    }
    const fail = () => {
      const req = waiting.get(id);
      if (req) {
        waiting.delete(id);
        req.reject(
          new Error(
            "Could not load chunk " + id + ". Keep the chunks folder beside index.html and try again.",
          ),
        );
      }
      script.remove();
    };
    script.src = "chunks/" + id + ".js";
    script.onload = () => {
      if (waiting.has(id)) fail();
      else script.remove();
    };
    script.onerror = fail;
    document.head.append(script);
    return promise;
  }
  function pointOn(theta, rOffsetX = 0, rOffsetY = 0) {
    const l = m.layout;
    return [
      l.center[0] + (l.radius[0] + rOffsetX) * Math.cos(theta),
      l.center[1] + (l.radius[1] + rOffsetY) * Math.sin(theta),
    ];
  }
  const pathPoint = (p) => p.map((v) => v.toFixed(2)).join(" ");
  function setupDiagram() {
    const l = m.layout;
    el("diagram").setAttribute(
      "viewBox",
      [l.center[0] - l.width / 2, l.center[1] - l.height / 2, l.width, l.height].join(" "),
    );
    const residues = Object.entries(m.residues),
      spread = Math.min(0.28, (Math.PI / Math.max(residues.length, 1)) * 0.78);
    const repeats = new Map();
    for (const [r] of residues) repeats.set(resName(r), (repeats.get(resName(r)) || 0) + 1);
    for (const [rid, r] of residues) {
      const angle = r.angle,
        pts = [];
      for (let i = 0; i <= 12; i++) pts.push(pointOn(angle - spread + (2 * spread * i) / 12, -34, -24));
      const line = svg("path", {
        d: "M " + pts.map(pathPoint).join(" L "),
        class: "contour",
        "data-residue": rid,
      });
      el("contours").append(line);
      segments.set(+rid, line);
      const [x, y] = pointOn(angle),
        g = svg("g", {
          class: "pocket-label",
          "data-residue": rid,
          transform: "translate(" + x + " " + y + ")",
        });
      const name =
        resName(rid) + (repeats.get(resName(rid)) > 1 ? " · " + (r.chain || r.segid || rid) : "");
      const width = Math.max(68, name.length * 8 + 17);
      g.append(svg("rect", { x: -width / 2, y: -14, width, height: 28 }));
      const text = svg("text", { x: 0, y: 1 });
      text.textContent = name;
      g.append(text);
      const title = svg("title");
      title.textContent = (r.chain || r.segid) + " / " + resName(rid) + " · residue index " + rid;
      g.append(title);
      el("residueLabels").append(g);
      labels.set(+rid, g);
    }
    for (const node of el("ligand").querySelectorAll(".atom-target")) {
      const n = +node.dataset.atom;
      nodes.set(n, node);
      node.setAttribute("role", "button");
      node.setAttribute("tabindex", "0");
      node.setAttribute("aria-label", "Select SDF atom " + n + ", " + byAtom.get(n).name);
      node.addEventListener("click", () => pickAtom(n));
      node.addEventListener("keydown", (e) => {
        if (e.key === "Enter" || e.key === " ") {
          e.preventDefault();
          pickAtom(n);
        }
      });
    }
    const buckets = new Map();
    m.contacts.forEach((c, id) => {
      const key = c.residue + "|" + [...c.anchors].sort((a, b) => a - b).join(",");
      if (!buckets.has(key)) buckets.set(key, []);
      buckets.get(key).push(id);
    });
    for (const ids of buckets.values())
      ids.forEach((id, j) => {
        const c = m.contacts[id],
          theta = m.residues[c.residue].angle,
          p = c.anchors.map((a) => l.points[a]);
        const start = [0, 1].map((k) => p.reduce((sum, q) => sum + q[k], 0) / p.length);
        const offset = j - (ids.length - 1) / 2,
          target = pointOn(theta + Math.max(-0.14, Math.min(0.14, offset * 0.028)), -34, -24);
        const dx = target[0] - start[0],
          dy = target[1] - start[1],
          len = Math.max(1, Math.hypot(dx, dy));
        const bend = Math.max(-42, Math.min(42, offset * 17));
        const control = [
          (start[0] + target[0]) / 2 - (bend * dy) / len,
          (start[1] + target[1]) / 2 + (bend * dx) / len,
        ];
        contactPaths[id] = {
          start,
          d: "M " + pathPoint(start) + " Q " + pathPoint(control) + " " + pathPoint(target),
        };
      });
  }
  function pickAtom(n) {
    pause();
    s.atom = n;
    s.contact = null;
    el("atom").value = n ?? "";
    buildTracks();
    requestFrame(s.wanted);
  }
  function pickContact(id) {
    const c = m.contacts[id];
    if (!c) return;
    pause();
    if (!matchesAtom(c, s.atom)) {
      s.atom = c.anchors[0];
      el("atom").value = s.atom;
      buildTracks();
    }
    s.contact = id;
    requestFrame(s.wanted);
  }
  function drawMap(rows, atom, chosen) {
    const residues = new Set(),
      focus = new Set(),
      lines = document.createDocumentFragment(),
      marks = document.createDocumentFragment();
    const sorted = [...rows].sort((a, b) => (a[0] === chosen) - (b[0] === chosen));
    for (const [id] of sorted) {
      const c = m.contacts[id],
        k = kinds[c.family],
        p = contactPaths[id];
      residues.add(c.residue);
      const prominent = chosen === null ? matchesAtom(c, atom) : id === chosen;
      if (prominent && (atom !== null || chosen !== null)) focus.add(c.residue);
      const group = svg("g", {
        "data-contact": id,
        "data-rule": c.rule,
        "data-anchors": c.anchors.join(" "),
        class: prominent ? "" : "edge-muted",
      });
      const label = svg("title");
      label.textContent = k.name + " · " + anchorName(c) + " → " + partnerName(c);
      group.append(
        label,
        svg("path", {
          d: p.d,
          class: "edge",
          stroke: k.color,
          "stroke-width": id === chosen ? 4 : 2.65,
          "stroke-dasharray": k.dash,
        }),
        svg("path", { d: p.d, class: "edge-hit" }),
      );
      group.addEventListener("click", () => pickContact(id));
      lines.append(group);
      if (c.family === "pi-stacking")
        marks.append(
          svg("circle", {
            cx: p.start[0],
            cy: p.start[1],
            r: 4.5,
            fill: "white",
            stroke: k.color,
            "stroke-width": 2,
            "data-ring": c.anchors.join(" "),
          }),
        );
    }
    const hydrogen = m.layout.hydrogens?.[atom];
    if (hydrogen) {
      const [x, y] = hydrogen.point,
        [px, py] = m.layout.points[hydrogen.parent];
      const g = svg("g", { "data-hydrogen": atom });
      g.append(
        svg("line", { x1: px, y1: py, x2: x, y2: y, stroke: "#536e61", "stroke-width": 1.7 }),
        svg("circle", { cx: x, cy: y, r: 9, fill: "#e1f4e8", stroke: "#007564", "stroke-width": 2 }),
      );
      const h = svg("text", { x, y: y + 4, "text-anchor": "middle", "font-size": 12, fill: "#174b3e" });
      h.textContent = "H";
      g.append(h);
      marks.append(g);
    }
    const matching = atom === null ? [] : rows.filter(([id]) => matchesAtom(m.contacts[id], atom));
    const annotated = chosen !== null ? rows.find(([id]) => id === chosen)
      : matching.length === 1 ? matching[0] : null;
    const annotation = el("annotation");
    annotation.replaceChildren();
    if (annotated) {
      const [id, distance] = annotated;
      const contact = m.contacts[id];
      const [x, y] = pointOn(m.residues[contact.residue].angle);
      const label = svg("text", { fill: kinds[contact.family].color });
      const ligand = contact.family === "pi-stacking" ? "Ring" : byAtom.get(contact.anchors[0]).name;
      const receptor = contact.family === "pi-stacking" ? "ring" : contact.receptorNames;
      label.textContent = ligand + " ··· " + receptor + "   " + distance.toFixed(2) + " Å";
      annotation.append(label);
      const bounds = el("diagram").viewBox.baseVal;
      const margin = Math.min(bounds.width / 2, label.getComputedTextLength() / 2 + 8);
      label.setAttribute("x", Math.max(bounds.x + margin, Math.min(bounds.x + bounds.width - margin, x)));
      label.setAttribute("y", y + 27);
    }
    el("edges").replaceChildren(lines);
    el("markers").replaceChildren(marks);
    for (const [rid, g] of labels) {
      g.classList.toggle("on", residues.has(rid));
      g.classList.toggle("focus", focus.has(rid));
      segments.get(rid).classList.toggle("on", residues.has(rid));
    }
    for (const [n, node] of nodes) {
      const on = n === atom || (chosen !== null && m.contacts[chosen].anchors.includes(n));
      node.classList.toggle("selected", on);
      node.setAttribute("aria-pressed", String(n === atom));
    }
  }
  function explain(c) {
    const p = m.rules[c.rule].parameters;
    if (c.family === "hydrogen-bond")
      return "Donor–acceptor ≤ " + p.distance + " Å · D–H–A " + p.DHA_angle.join(" to ") + "°";
    if (c.family === "pi-stacking")
      return (
        "Centroids ≤ " +
        p.distance +
        " Å · planes " +
        p.plane_angle.join(" to ") +
        "° · normal–centroid ≤ " +
        p.normal_to_centroid_angle[1] +
        "°" +
        (p.intersect_radius ? " · intersection ≤ " + p.intersect_radius + " Å" : "")
      );
    return (
      (c.family === "salt-bridge" ? "Opposite charge sites" : "Hydrophobic sites") +
      " ≤ " +
      p.distance +
      " Å"
    );
  }
  function drawInspector(rows, atom, chosen) {
    const filtered = rows.filter((r) => matchesAtom(m.contacts[r[0]], atom));
    el("count").textContent = filtered.length + (filtered.length === 1 ? " contact" : " contacts");
    const detail = el("detail");
    detail.replaceChildren();
    detail.hidden = chosen === null;
    if (chosen !== null) {
      const c = m.contacts[chosen],
        r = rows.find((r) => r[0] === chosen);
      const geom = [(c.family === "pi-stacking" ? "Centroids " : "Distance ") + r[1].toFixed(2) + " Å"];
      if (r[2] !== null) geom.push("D–H–A " + r[2].toFixed(1) + "°");
      if (r[3] !== null) geom.push("Planes " + r[3].toFixed(1) + "°");
      if (r[4] !== null) geom.push("Normal–centroid " + r[4].toFixed(1) + "°");
      if (r[5] !== null) geom.push("Intersection " + r[5].toFixed(2) + " Å");
      detail.append(
        html("strong", kinds[c.family].name + " · " + shortRules[c.rule]),
        html("p", anchorName(c) + " → " + partnerName(c)),
        html("p", geom.join(" · ")),
        html("p", "ProLIF " + c.rule + " · " + explain(c)),
      );
    }
    const list = el("activeList");
    list.replaceChildren();
    for (const row of filtered) {
      const c = m.contacts[row[0]],
        b = html("button", undefined, "contact-item");
      b.type = "button";
      b.dataset.id = row[0];
      b.setAttribute("aria-pressed", String(row[0] === chosen));
      b.title = kinds[c.family].name + " · inspect geometry and rule";
      b.append(
        swatch(c.family),
        html("span", anchorName(c) + " → " + partnerName(c)),
        html("span", row[1].toFixed(2) + " Å", "contact-distance"),
      );
      b.onclick = () => pickContact(row[0]);
      list.append(b);
    }
    if (!filtered.length)
      list.append(
        html(
          "p",
          !visible.size ? "All interaction types hidden." : atom === null
            ? "No visible contacts in this saved frame."
            : "No visible contact for atom " + atom + " in this saved frame.",
          "empty",
        ),
      );
  }
  function mergedRuns(runs) {
    const sorted = runs.map((r) => r.slice()).sort((a, b) => a[0] - b[0]),
      out = [];
    for (const run of sorted) {
      const last = out[out.length - 1];
      if (last && run[0] <= last[1] + 1) last[1] = Math.max(last[1], run[1]);
      else out.push(run);
    }
    return out;
  }
  function frac(pos) {
    return s.begin === s.end
      ? 0.5
      : (axisValues[pos] - axisValues[s.begin]) / (axisValues[s.end] - axisValues[s.begin]);
  }
  function nearest(x) {
    const f = Math.max(0, Math.min(1, x)),
      value = axisValues[s.begin] + f * (axisValues[s.end] - axisValues[s.begin]);
    const right = Math.min(s.end, Math.max(s.begin, lower(axisValues, value)));
    return right > s.begin && value - axisValues[right - 1] < axisValues[right] - value
      ? right - 1
      : right;
  }
  function buildTracks() {
    const selected = s.atom,
      container = el("tracks");
    container.replaceChildren();
    currentTracks = [];
    const tracks = [],
      boundaries = new Set();
    if (selected === null) {
      for (const [family, k] of Object.entries(kinds)) {
        if (!visible.has(family)) continue;
        const spans = m.contacts.filter((c) => c.family === family).flatMap((c) => c.runs);
        tracks.push({ name: k.name, family, runs: mergedRuns(spans) });
      }
    } else {
      m.contacts.forEach((c, id) => {
        if (!visible.has(c.family) || !matchesAtom(c, selected) || !c.runs.some(([a, b]) => a <= s.end && b >= s.begin)) return;
        for (const [a, b] of c.runs) {
          if (a > s.begin && a <= s.end) boundaries.add(a);
          if (b + 1 > s.begin && b + 1 <= s.end) boundaries.add(b + 1);
        }
        tracks.push({
          name: partnerName(c),
          sub: shortRules[c.rule] + " · " + c.ligand.map((i) => m.sites[i].name).join(" "),
          family: c.family,
          runs: c.runs,
          id,
        });
      });
      tracks.sort((a, b) => a.name.localeCompare(b.name) || a.sub.localeCompare(b.sub));
    }
    changes = [...boundaries].sort((a, b) => a - b);
    el("timelineHint").textContent =
      selected === null
        ? "Click a ligand atom in either view to follow its partners."
        : "SDF " +
          selected +
          " · " +
          byAtom.get(selected).name +
          " · one row per contact partner and rule. Click a band to seek.";
    for (const t of tracks) {
      const row = html("div", undefined, "track");
      if (t.id !== undefined) row.dataset.contact = t.id;
      const title = html("span", t.name, "track-name");
      if (t.sub) title.append(html("small", t.sub));
      const strip = html("div", undefined, "strip");
      strip.setAttribute("role", "slider");
      strip.tabIndex = 0;
      strip.setAttribute("aria-label", t.name + " timeline");
      strip.setAttribute("aria-valuemin", m.frames[s.begin][0]);
      strip.setAttribute("aria-valuemax", m.frames[s.end][0]);
      const graphic = svg("svg", {
          viewBox: "0 0 1000 24",
          preserveAspectRatio: "none",
          "aria-hidden": "true",
        }),
        parts = [];
      let count = 0;
      for (const [a, b] of t.runs) {
        const lo = Math.max(a, s.begin),
          hi = Math.min(b, s.end);
        if (lo > hi) continue;
        count += hi - lo + 1;
        const left = lo === s.begin ? 0 : (frac(lo - 1) + frac(lo)) * 500,
          right = hi === s.end ? 1000 : (frac(hi) + frac(hi + 1)) * 500;
        parts.push("M" + left.toFixed(3) + " 4H" + right.toFixed(3) + "V20H" + left.toFixed(3) + "Z");
      }
      graphic.append(svg("path", { d: parts.join(" "), fill: kinds[t.family].color }));
      strip.append(graphic, html("i", undefined, "track-cursor"));
      function seekEvent(pos) {
        pause();
        s.contact = t.id !== undefined && t.runs.some(([a, b]) => a <= pos && b >= pos) ? t.id : null;
        requestFrame(pos);
      }
      strip.onclick = (e) => {
        const box = strip.getBoundingClientRect();
        seekEvent(nearest((e.clientX - box.left) / box.width));
      };
      strip.onkeydown = (e) => {
        if (e.key === "ArrowLeft" || e.key === "ArrowRight") {
          e.preventDefault();
          e.stopPropagation();
          seekEvent(clamp(s.wanted + (e.key === "ArrowRight" ? 1 : -1)));
        }
      };
      strip.title = t.name + " · " + count + " of " + (s.end - s.begin + 1) + " samples";
      row.append(
        title,
        strip,
        html("span", Math.round((100 * count) / (s.end - s.begin + 1)) + "%", "percent"),
      );
      container.append(row);
      currentTracks.push(strip);
    }
    if (!tracks.length)
      container.append(
        html("p", visible.size ? "No visible contacts for this atom in the interval." : "All interaction types hidden.", "empty"),
      );
    el("axis").replaceChildren(html("span", axisLabel(s.begin)), html("span", axisLabel(s.end)));
    el("windowLabel").textContent = "Frames " + m.frames[s.begin][0] + " to " + m.frames[s.end][0];
    if (el("exportInterval")) {
      const url = new URL("export.html", location.href);
      url.searchParams.set("first", m.frames[s.begin][0]);
      url.searchParams.set("last", m.frames[s.end][0]);
      url.searchParams.set("style", style);
      url.searchParams.set("families", [...visible].join(","));
      el("exportInterval").href = url;
    }
    syncIntervalFields();
    el("slider").min = s.begin;
    el("slider").max = s.end;
    updateCursor(clamp(s.pos));
  }
  function syncIntervalFields() {
    const time = el("intervalUnit").value === "ps";
    el("firstLabel").textContent = time ? "From (ps)" : "First frame";
    el("lastLabel").textContent = time ? "Through (ps)" : "Last frame";
    for (const [id, pos] of [["first", s.begin], ["last", s.end]]) {
      el(id).step = time ? "any" : "1";
      el(id).value = m.frames[pos][time ? 1 : 0];
    }
  }
  function nextChange(i) {
    const n = lower(changes, i + 1);
    return n < changes.length ? changes[n] : null;
  }
  function updateCursor(i) {
    el("tracks").parentElement.style.setProperty("--time-pos", 100 * frac(i) + "%");
    for (const strip of currentTracks) {
      strip.setAttribute("aria-valuenow", m.frames[i][0]);
    }
    el("change").disabled = s.atom === null || nextChange(i) === null;
  }
  function clamp(i) {
    return Math.max(s.begin, Math.min(s.end, i));
  }
  function pause() {
    s.playing = false;
    clearTimeout(timer);
    timer = null;
    el("playText").textContent = "Play";
    el("playIcon").textContent = "▶";
    el("play").setAttribute("aria-label", "Play");
  }
  function play() {
    if (s.playing) {
      pause();
      return;
    }
    if (s.begin === s.end) return;
    s.playing = true;
    el("playText").textContent = "Pause";
    el("playIcon").textContent = "Ⅱ";
    el("play").setAttribute("aria-label", "Pause");
    requestFrame(s.pos >= s.end ? s.begin : clamp(s.pos + 1));
  }
  function arm() {
    clearTimeout(timer);
    if (!s.playing) return;
    if (s.pos >= s.end) {
      pause();
      return;
    }
    timer = setTimeout(() => requestFrame(s.pos + 1), 1000 / Number(el("speed").value));
  }
  function requestFrame(i) {
    s.wanted = clamp(i);
    revision++;
    void flush();
  }
  function pocketFailed(e) {
    el("pocketError").hidden = false;
    el("pocketError").textContent = "3D view unavailable. " + (e.message || String(e));
    el("home").disabled = true;
    if (pocket) {
      try {
        pocket.dispose();
      } catch {}
      pocket = null;
    }
  }
  async function flush() {
    if (busy) return;
    busy = true;
    try {
      while (done !== revision) {
        const token = revision,
          i = s.wanted,
          id = Math.floor(i / m.chunkSize);
        try {
          const part = await chunk(id);
          if (token !== revision) continue;
          const local = i % m.chunkSize,
            rows = part.rows[local].filter((row) => visible.has(m.contacts[row[0]].family)),
            length = m.sites.length * 3;
          const xyz = part.xyz.subarray(local * length, (local + 1) * length),
            atom = s.atom;
          const chosen =
            rows.some((r) => r[0] === s.contact) && matchesAtom(m.contacts[s.contact], atom)
              ? s.contact
              : null;
          if (pocket) {
            try {
              await pocket.draw(xyz, rows, atom, chosen, m.frames[i][0], style, part.secondary?.[local]);
            } catch (e) {
              pocketFailed(e);
            }
          }
          s.pos = i;
          s.rows = rows;
          if (token === revision) s.contact = chosen;
          drawMap(rows, atom, chosen);
          drawInspector(rows, atom, chosen);
          updateCursor(i);
          el("clock").textContent = formatTime(m.frames[i][1]);
          el("frameNo").textContent = m.frames[i][0].toLocaleString("en-US");
          el("slider").value = i;
          el("slider").setAttribute(
            "aria-valuetext",
            "Source frame " + m.frames[i][0] + ", " + positionLabel(i),
          );
          el("prev").disabled = i === s.begin;
          el("next").disabled = i === s.end;
          el("play").disabled = s.begin === s.end;
          document.body.dataset.frame = String(m.frames[i][0]);
          el("error").hidden = true;
          if (
            s.playing &&
            local >= m.chunkSize - 4 &&
            i < s.end &&
            id < Math.floor(s.end / m.chunkSize)
          )
            void chunk(id + 1).catch(() => {});
        } catch (e) {
          if (token === revision) {
            pause();
            el("error").hidden = false;
            el("error").textContent = e.message || String(e);
          }
        }
        done = token;
      }
    } finally {
      busy = false;
      arm();
    }
  }
  function interval(a, b) {
    if (a > b || a < 0 || b >= m.frames.length) return;
    pause();
    s.begin = a;
    s.end = b;
    s.contact = null;
    buildTracks();
    requestFrame(clamp(s.wanted));
  }
  async function downloadInterval() {
    const button = el("downloadRange");
    const {begin, end} = s;
    const view = {style, families: [...visible]};
    button.disabled = true;
    try {
      const response = await fetch("assets/report-template.txt");
      if (!response.ok) throw new Error("Could not load the offline report template.");
      const template = await response.text();
      const ids = new Map(), contacts = [];
      for (const [id,c] of m.contacts.entries()) {
        const runs = c.runs.filter(([a,b]) => a <= end && b >= begin)
          .map(([a,b]) => [Math.max(a,begin)-begin, Math.min(b,end)-begin]);
        if (!runs.length) continue;
        ids.set(id,contacts.length);
        contacts.push({...c,runs});
      }
      const data = {...m, frames:m.frames.slice(begin,end+1), contacts, view};
      const json = value => JSON.stringify(value).replace(/</g,"\\u003c");
      const [head,tail] = template.split("<!--REPORT-CHUNKS-->");
      if (tail === undefined || !head.includes("<!--REPORT-MANIFEST-->"))
        throw new Error("Invalid offline report template.");
      const parts = [head.replace("<!--REPORT-MANIFEST-->", () => json(data))];
      const stride = m.sites.length * 3;
      for (let first=begin, index=0; first<=end; first+=m.chunkSize, index++) {
        const count = Math.min(m.chunkSize,end-first+1);
        const coords = new Float32Array(count*stride), rows=[], secondary=[];
        let part;
        for (let j=0;j<count;j++) {
          const i=first+j, local=i % m.chunkSize;
          if (!part || !local) part=await chunk(Math.floor(i/m.chunkSize));
          coords.set(part.xyz.subarray(local*stride,(local+1)*stride),j*stride);
          rows.push(part.rows[local].map(([id,...values])=>[ids.get(id),...values]));
          if (part.secondary?.length) secondary.push(part.secondary[local]);
        }
        const bytes = new Uint8Array(coords.buffer), segments=[];
        for (let k=0;k<bytes.length;k+=8192)
          segments.push(String.fromCharCode(...bytes.subarray(k,k+8192)));
        parts.push('<script type="application/json" id="chunk-'+index+'">'+
          json({xyz:btoa(segments.join("")),rows,secondary})+'</script>\n');
      }
      const url=URL.createObjectURL(new Blob([...parts,tail],{type:"text/html"}));
      const link=document.createElement("a");
      link.href=url;
      link.download="ligpeek-tyk2-"+m.frames[begin][0]+"-"+m.frames[end][0]+".html";
      link.click();
      setTimeout(()=>URL.revokeObjectURL(url),60000);
    } catch(error) {
      el("error").textContent=error.message;
      el("error").hidden=false;
    } finally {
      button.disabled=false;
    }
  }

  function setup() {
    if (el("downloadRange")) el("downloadRange").onclick = downloadInterval;
    el("title").textContent = m.title;
    document.title = m.title + " · LigPeek";
    const t = m.frames.map((f) => f[1]);
    timeAxis = t.every((v, i) => v !== null && (i === 0 || v > t[i - 1]));
    axisValues = timeAxis ? t : m.frames.map((f) => f[0]);
    for (const [n, site] of [...byAtom].sort((a, b) => a[0] - b[0]))
      el("atom").add(new Option(n + " · " + site.name, n));
    for (const [family, k] of Object.entries(kinds)) {
      const label = html("button", undefined, "family-toggle");
      label.type = "button";
      label.dataset.family = family;
      label.setAttribute("aria-pressed", String(visible.has(family)));
      label.onclick = () => {
        if (visible.has(family)) visible.delete(family);
        else visible.add(family);
        label.setAttribute("aria-pressed", String(visible.has(family)));
        buildTracks();
        requestFrame(s.wanted);
      };
      label.append(swatch(family), document.createTextNode(k.name));
      el("legend").append(label);
    }
    const styles = el("receptorStyle");
    if (!m.backbonePaths?.length) {
      const option = styles.querySelector('[value="cartoon"]');
      option.disabled = true;
      option.textContent = m.backbonePaths ? "Cartoon · no complete backbone" : "Cartoon · rebuild from trajectory";
      if (style === "cartoon") style = "ball-stick";
    }
    styles.value = style;
    styles.onchange = () => {
      style = styles.value;
      buildTracks();
      requestFrame(s.wanted);
    };
    setupDiagram();
    buildTracks();
    el("atom").onchange = () => pickAtom(el("atom").value === "" ? null : Number(el("atom").value));
    el("numbers").onchange = () => el("diagram").classList.toggle("numbers", el("numbers").checked);
    el("play").onclick = play;
    el("prev").onclick = () => {
      pause();
      requestFrame(s.wanted - 1);
    };
    el("next").onclick = () => {
      pause();
      requestFrame(s.wanted + 1);
    };
    // Scrub on the same physical time axis as the contact bands, including unevenly spaced frames.
    const slider = el("slider");
    function seekPointer(e) {
      const box = slider.getBoundingClientRect();
      pause();
      requestFrame(nearest((e.clientX - box.left) / box.width));
    }
    slider.onpointerdown = (e) => {
      if (e.button !== 0 || !e.isPrimary) return;
      e.preventDefault();
      slider.focus({ preventScroll: true });
      slider.setPointerCapture(e.pointerId);
      seekPointer(e);
    };
    slider.onpointermove = (e) => {
      if (slider.hasPointerCapture(e.pointerId)) seekPointer(e);
    };
    el("slider").oninput = () => {
      pause();
      requestFrame(+el("slider").value);
    };
    el("speed").onchange = arm;
    el("change").onclick = () => {
      const n = nextChange(s.pos);
      if (n !== null) {
        pause();
        s.contact = null;
        requestFrame(n);
      }
    };
    el("full").onclick = () => interval(0, m.frames.length - 1);
    el("intervalUnit").options[1].disabled = !timeAxis;
    el("intervalUnit").onchange = syncIntervalFields;
    el("windowForm").onsubmit = (e) => {
      e.preventDefault();
      const a = +el("first").value,
        b = +el("last").value;
      if (el("intervalUnit").value === "ps") {
        const end = b + Math.max(1e-8, Math.abs(b) * 1e-8);
        const lo = lower(axisValues, a - Math.max(1e-8, Math.abs(a) * 1e-8));
        let hi = lower(axisValues, end);
        if (axisValues[hi] !== end) hi--;
        if (a <= b && lo <= hi) {
          interval(lo, hi);
          el("first").closest("details").open = false;
        } else {
          el("error").textContent = "The requested time interval contains no saved frames.";
          el("error").hidden = false;
        }
        return;
      }
      const lo = lower(m.frames, a, (f) => f[0]),
        hi = lower(m.frames, b, (f) => f[0]);
      if (lo <= hi && m.frames[lo]?.[0] === a && m.frames[hi]?.[0] === b) {
        interval(lo, hi);
        el("first").closest("details").open = false;
      } else {
        el("error").textContent = "Choose two saved source frame numbers in ascending order.";
        el("error").hidden = false;
      }
    };
    el("home").onclick = () => pocket?.reset();
    document.addEventListener("keydown", (e) => {
      if (
        e.defaultPrevented ||
        e.altKey ||
        e.ctrlKey ||
        e.metaKey ||
        e.target.closest("input,select,textarea,button,summary,[role=slider],[role=button],dialog")
      )
        return;
      if (e.key === " ") {
        e.preventDefault();
        play();
      } else if (e.key === "ArrowRight" || e.key === "ArrowLeft") {
        e.preventDefault();
        pause();
        requestFrame(s.wanted + (e.key === "ArrowRight" ? 1 : -1));
      }
    });
    const method = el("methodBody");
    method.append(html("p", m.frames.length.toLocaleString("en-US") + " saved frames · " +
      positionLabel(0) + " to " + positionLabel(m.frames.length - 1) + " · " + m.trajectory));
    if (m.backbonePaths?.length) method.append(html("p", "Cartoon uses per-frame DSSP assignments from MDTraj " + m.dsspVersion + " on the receptor backbone. Connected pocket segments extend by up to four residues at each end."));
    const ligand = m.ligand;
    method.append(html("p", "Analyzed ligand: " + [ligand.chain || ligand.segid, ligand.resname, ligand.resid]
      .filter(v => v !== undefined && v !== "").join(" / ") + " (resindex " + ligand.resindex + "). " + ligand.mapping + "."));
    if (m.inputs) method.append(html("p", "Inputs: " + [...new Set(Object.values(m.inputs))].join(" · ")));
    if (m.analysisSettings) {
      const a = m.analysisSettings;
      method.append(html("p", "Original analysis: source frames " + a.start_inclusive + " through " +
        (a.stop_exclusive - 1) + " requested, stride " + a.stride + ". This report contains " + m.frames.length + " saved samples."));
    }
    method.append(
      html(
        "p",
        "Source frames and times come from " +
          m.trajectory +
          ". Pocket coordinates are in angstroms, imaged and rigidly aligned for display. The 2D pocket contours are schematic and stay fixed during playback.",
      ),
      html(
        "p",
        "Timelines show observed samples. The percentage is the fraction of saved samples in the selected interval. Playback speed is in saved frames per second. Timelines use source frame numbers when times are missing or non-increasing.",
      ),
    );
    if (m.ligand.donor_sites_without_hydrogen_coordinates_sdf?.length)
      method.append(
        html(
          "p",
          "Missing ligand donor hydrogen coordinates at SDF sites " +
            m.ligand.donor_sites_without_hydrogen_coordinates_sdf.join(", ") +
            ".",
        ),
      );
    for (const rule of Object.keys(m.rules))
      method.append(html("p", rule + " · " + explain({ rule, family: m.rules[rule].interaction })));
    method.append(
      html(
        "p",
        "LigPeek " +
          m.playerVersion +
          " · ProLIF " +
          m.software.prolif +
          " · RDKit " +
          m.software.rdkit +
          " · MDAnalysis " +
          m.software.MDAnalysis +
          " · OpenMM " +
          m.software.openmm +
          " · Mol* 5.13.1",
      ),
    );
    const refs = html("p", "Scientific software and methods · ");
    for (const [label,url] of [
      ["ProLIF","https://doi.org/10.1186/s13321-021-00548-6"],
      ["Mol*","https://doi.org/10.1093/nar/gkab314"],
      ["MDAnalysis","https://www.mdanalysis.org/pages/citations/"],
      ["RDKit","https://www.rdkit.org/"], ["OpenMM","https://openmm.org/"],
      ["MDTraj","https://mdtraj.org/"], ["DSSP","https://doi.org/10.1002/bip.360221211"],
      ["NumPy","https://numpy.org/"], ["NetworkX","https://networkx.org/"]]) {
      const link=html("a",label); link.href=url; refs.append(link,document.createTextNode("  "));
    }
    method.append(refs);
    const notices = html("a", "Open-source licenses");
    notices.href = "assets/third-party-notices.txt";
    const fonts = html("a", "IBM Plex font license");
    fonts.href = "assets/plex-license.txt";
    if (el("offlineLicenses")) {
      const licenses = JSON.parse(el("offlineLicenses").textContent);
      notices.href = licenses["third-party-notices.txt"];
      fonts.href = licenses["plex-license.txt"];
      notices.download = "third-party-notices.txt";
      fonts.download = "plex-license.txt";
    }
    method.append(notices, document.createTextNode(" · "), fonts);
    el("methodsBtn").onclick = () => {
      pause();
      el("methods").showModal();
    };
    el("closeMethods").onclick = () => el("methods").close();
    try {
      pocket = window.MDPocket.create(el("pocket"), m, (pick) => {
        if ("contact" in pick) {
          pickContact(pick.contact);
          return;
        }
        const site = m.sites[pick.site];
        if (site.sdf !== null) pickAtom(site.sdf);
        else if (site.residue === null) {
          const match = s.rows.find((r) => m.contacts[r[0]].ligand.includes(pick.site));
          if (match) pickContact(match[0]);
        } else {
          const row = s.rows.find((r) => m.contacts[r[0]].receptor.includes(pick.site));
          if (row) pickContact(row[0]);
        }
      });
    } catch (e) {
      pocketFailed(e);
    }
    requestFrame(0);
  }
  setup();
})();
