// GeoFEM-Bench leaderboard: reads data/leaderboard.json and draws the track view and the per-task heatmap.
(function () {
  "use strict";
  var state = { data: null, track: "1", sortKey: "rank", sortDir: 1, tier: "all" };
  var tip = document.getElementById("tip");
  var fmt3 = function (x) { return x.toFixed(3); };
  var fmt2 = function (x) { return x.toFixed(2); };
  function esc(s) { return String(s).replace(/[&<>"]/g, function (c) { return { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]; }); }

  // theme toggle: light <-> dark, stored
  document.getElementById("theme").addEventListener("click", function () {
    var root = document.documentElement;
    var cur = root.getAttribute("data-theme") || (matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light");
    var next = cur === "dark" ? "light" : "dark";
    root.setAttribute("data-theme", next);
    localStorage.setItem("gfb-theme", next);
  });

  function showTip(html, ev) {
    tip.innerHTML = html; tip.hidden = false;
    var r = tip.getBoundingClientRect(), x = ev.clientX + 14, y = ev.clientY + 14;
    if (x + r.width > innerWidth - 8) x = ev.clientX - r.width - 14;
    if (y + r.height > innerHeight - 8) y = ev.clientY - r.height - 14;
    tip.style.left = x + "px"; tip.style.top = y + "px";
  }
  function hideTip() { tip.hidden = true; }

  function entriesOf(track) { return state.data.entries.filter(function (e) { return String(e.track) === track; }); }

  // ---- chart: horizontal bars from the baseline with 95 % whiskers, one series, rows labelled directly
  function drawChart() {
    var es = entriesOf(state.track).slice().sort(function (a, b) { return a.rank - b.rank; });
    var el = document.getElementById("chart");
    var cw = el.clientWidth || 1000, narrow = cw < 640;
    // wide: labels left of the bars, drawn at 1000 units and scaled; narrow: labels above the bars, drawn at true width
    var W = narrow ? cw : 1000, rowH = narrow ? 62 : 70, top = 8, labelW = narrow ? 0 : 260, right = narrow ? 52 : 70, axisH = 30;
    var H = top + es.length * rowH + axisH, x0 = labelW, x1 = W - right;
    var X = function (v) { return x0 + v * (x1 - x0); };
    var s = '<svg viewBox="0 0 ' + W + " " + H + '" aria-hidden="true">';
    [0, 0.25, 0.5, 0.75, 1].forEach(function (t) {
      s += '<line class="grid" x1="' + X(t) + '" x2="' + X(t) + '" y1="' + top + '" y2="' + (H - axisH + 4) + '"/>';
      s += '<text class="tick" x="' + X(t) + '" y="' + (H - 8) + '" text-anchor="middle">' + t.toFixed(2) + "</text>";
    });
    es.forEach(function (e, i) {
      var cy = top + i * rowH + (narrow ? 40 : rowH / 2), bh = narrow ? 14 : 18, w = Math.max(0, X(e.score) - x0);
      s += '<g class="row" tabindex="0" data-id="' + e.id + '">';
      var agent = esc(e.agent.replace(/ \(.*\)$/, ""));
      if (narrow) {
        s += '<text class="lbl" x="0" y="' + (cy - 16) + '">' + esc(e.model) + ' <tspan class="sub">' + esc(e.software) + "</tspan></text>";
      } else {
        s += '<text class="lbl" x="0" y="' + (cy - 10) + '">' + esc(e.model) + "</text>";
        s += '<text class="sub" x="0" y="' + (cy + 7) + '">' + agent + "</text>";
        s += '<text class="sub" x="0" y="' + (cy + 23) + '">' + esc(e.software) + "</text>";
      }
      // bar with 4px rounded data end, square at the baseline
      var r = Math.min(4, w), y = cy - bh / 2;
      s += '<path class="bar" d="M' + x0 + "," + y + "H" + (x0 + w - r) + "a" + r + "," + r + " 0 0 1 " + r + "," + r +
        "V" + (y + bh - r) + "a" + r + "," + r + " 0 0 1 -" + r + "," + r + "H" + x0 + 'Z"/>';
      var lo = X(e.ci95[0]), hi = X(e.ci95[1]);
      s += '<line class="whisk" x1="' + lo + '" x2="' + hi + '" y1="' + cy + '" y2="' + cy + '"/>';
      s += '<line class="whisk" x1="' + lo + '" x2="' + lo + '" y1="' + (cy - 6) + '" y2="' + (cy + 6) + '"/>';
      s += '<line class="whisk" x1="' + hi + '" x2="' + hi + '" y1="' + (cy - 6) + '" y2="' + (cy + 6) + '"/>';
      s += '<text class="val" x="' + (hi + 8) + '" y="' + (cy + 5) + '">' + fmt3(e.score) + "</text>";
      s += '<rect class="hit" x="0" y="' + (top + i * rowH) + '" width="' + W + '" height="' + rowH + '"/>';
      s += "</g>";
    });
    s += "</svg>";
    el.innerHTML = s;
    el.setAttribute("aria-label", "Scores: " + es.map(function (e) {
      return e.model + " " + fmt3(e.score) + " (95 % interval " + fmt3(e.ci95[0]) + " to " + fmt3(e.ci95[1]) + ")";
    }).join("; "));
    el.querySelectorAll(".row").forEach(function (g) {
      var e = state.data.entries.find(function (x) { return x.id === g.dataset.id; });
      var html = "<b>" + esc(e.model) + "</b>" + esc(e.agent) + "<br>" + esc(e.software) + "<br>Score " + fmt3(e.score) + "<br>95 % interval " + fmt3(e.ci95[0]) + " to " + fmt3(e.ci95[1]) +
        "<br>Tier A " + fmt2(e.tiers.A) + " · B " + fmt2(e.tiers.B) + " · C " + fmt2(e.tiers.C);
      g.addEventListener("mousemove", function (ev) { showTip(html, ev); });
      g.addEventListener("mouseleave", hideTip);
      g.addEventListener("focus", function () { var r = g.getBoundingClientRect(); showTip(html, { clientX: r.left + 280, clientY: r.top }); });
      g.addEventListener("blur", hideTip);
    });
  }

  // ---- table
  function sortVal(e, k) {
    if (k === "tA" || k === "tB" || k === "tC") return e.tiers[k[1]];
    return e[k];
  }
  function drawTable() {
    var es = entriesOf(state.track).slice();
    es.sort(function (a, b) {
      var va = sortVal(a, state.sortKey), vb = sortVal(b, state.sortKey);
      if (typeof va === "string") return state.sortDir * va.localeCompare(vb);
      return state.sortDir * (va - vb);
    });
    var tb = document.querySelector("#board-table tbody");
    tb.innerHTML = es.map(function (e) {
      return "<tr>" +
        '<td class="num rank">' + e.rank + "</td>" +
        '<td><div class="m-name">' + esc(e.model) + (e.provisional ? " (provisional)" : "") + '</div><div class="m-sub">' + esc(e.model_detail) + "</div>" +
        '<div class="m-sub">' + esc(e.agent) + '</div><div class="note">' + esc(e.note) +
        ' <a href="' + e.records + '">' + (e.issue ? "Submission" : "Records") + "</a></div></td>" +
        '<td><div>' + esc(e.program) + '</div><div class="m-sub">' + esc(e.interface) + '</div><div class="m-sub">' + esc(e.protocol) + "</div></td>" +
        '<td class="num"><span class="score">' + fmt3(e.score) + '</span><span class="ci">' + fmt2(e.ci95[0]) + "–" + fmt2(e.ci95[1]) + "</span></td>" +
        '<td class="num">' + fmt2(e.tiers.A) + "</td>" +
        '<td class="num">' + fmt2(e.tiers.B) + "</td>" +
        '<td class="num">' + fmt2(e.tiers.C) + "</td>" +
        '<td class="num">' + e.full + " / " + e.timeouts + '<span class="ci">' + e.answered + " of 54 answered</span></td>" +
        '<td class="num">' + e.median_min.toFixed(1) + " min</td>" +
        '<td class="date">' + e.date + '<div class="m-sub">' + (/^\d/.test(e.version) ? "v" : "") + esc(e.version) + "</div></td>" +
        "</tr>";
    }).join("");
    document.querySelectorAll("#board-table th").forEach(function (th) {
      th.setAttribute("aria-sort", th.dataset.k === state.sortKey ? (state.sortDir > 0 ? "ascending" : "descending") : "none");
    });
  }
  document.querySelectorAll("#board-table th").forEach(function (th) {
    th.tabIndex = 0;
    var go = function () {
      var k = th.dataset.k;
      if (state.sortKey === k) state.sortDir = -state.sortDir;
      else { state.sortKey = k; state.sortDir = (k === "rank" || k === "model" || k === "program" || k === "date" || k === "median_min") ? 1 : -1; }
      drawTable();
    };
    th.addEventListener("click", go);
    th.addEventListener("keydown", function (ev) { if (ev.key === "Enter" || ev.key === " ") { ev.preventDefault(); go(); } });
  });

  // ---- tabs
  var tabs = Array.prototype.slice.call(document.querySelectorAll('[role="tab"]'));
  function selectTrack(t, focus) {
    state.track = t; state.sortKey = "rank"; state.sortDir = 1;
    tabs.forEach(function (b) {
      var on = b.dataset.track === t;
      b.setAttribute("aria-selected", on); b.tabIndex = on ? 0 : -1;
      if (on && focus) b.focus();
    });
    document.getElementById("panel").setAttribute("aria-labelledby", "tab-" + t);
    var tr = state.data.tracks[t];
    document.getElementById("track-summary").textContent = tr.summary;
    document.getElementById("track-note").textContent = t === "2"
      ? "Track 2 has two entries, submitted in issue #1 and pull request #2 and checked by the maintainers from their records. The second is provisional. Track 2 scores are not ranked against Track 1."
      : "Every Track 1 entry so far drives Tellus3D through its MCP server; entries with other FE programs are welcome.";
    drawChart(); drawTable();
    history.replaceState(null, "", "#track-" + t);
  }
  tabs.forEach(function (b, i) {
    b.addEventListener("click", function () { selectTrack(b.dataset.track); });
    b.addEventListener("keydown", function (ev) {
      if (ev.key === "ArrowRight" || ev.key === "ArrowLeft") {
        var j = (i + (ev.key === "ArrowRight" ? 1 : -1) + tabs.length) % tabs.length;
        selectTrack(tabs[j].dataset.track, true);
      }
    });
  });

  // ---- heatmap: sequential one-hue ramp, zero marked apart, numbers in every cell double as the table view
  function cellColor(v) {
    if (v <= 0) return ["var(--zero)", "light"];
    var steps = ["--seq-1", "--seq-2", "--seq-3", "--seq-4", "--seq-5", "--seq-6"];
    var i = Math.min(steps.length - 1, Math.floor(v * steps.length - 1e-9));
    var dark = document.documentElement.getAttribute("data-theme") === "dark" ||
      (!document.documentElement.getAttribute("data-theme") && matchMedia("(prefers-color-scheme: dark)").matches);
    var whiteText = dark ? i < 3 : i >= 4;  // white on the deep steps, ink on the pale ones (>= 4.5:1 either way)
    return ["var(" + steps[i] + ")", whiteText ? "dark" : "light"];
  }
  function drawHeat() {
    var t1 = entriesOf("1").sort(function (a, b) { return a.rank - b.rank; });
    var t2 = entriesOf("2").sort(function (a, b) { return a.rank - b.rank; });
    var cols = t1.concat([null], t2);
    var head = '<tr><th class="track-h" scope="col"></th><th class="track-h" colspan="' + t1.length + '" scope="colgroup">Track 1 · FE package</th>' +
      '<th class="gap"></th><th class="track-h" colspan="' + t2.length + '" scope="colgroup">Track 2 · own code</th></tr><tr><th class="task-h" scope="col">Task</th>' +
      cols.map(function (e) { return e ? '<th scope="col">' + esc(e.model) + '<span class="th-sub">' + esc(e.software.replace(/ \(.*\)$/, "")) + "</span></th>" : '<th class="gap"></th>'; }).join("") + "</tr>";
    document.querySelector("#heat thead").innerHTML = head;
    var tasks = state.data.tasks.filter(function (t) { return state.tier === "all" || t.tier === state.tier; })
      .sort(function (a, b) { return a.tier.localeCompare(b.tier) || a.id.localeCompare(b.id); });
    document.querySelector("#heat tbody").innerHTML = tasks.map(function (t) {
      return '<tr><th scope="row" title="' + esc(t.title) + '"><span class="tier">' + t.tier + "</span>" + esc(t.id) + "</th>" +
        cols.map(function (e) {
          if (!e) return '<td class="gap"></td>';
          var v = t.scores[e.id], c = cellColor(v);
          return '<td><div class="cell ' + c[1] + '" style="background:' + c[0] + '" data-t="' + t.id + '" data-e="' + e.id + '">' +
            (v === 1 ? "1" : v.toFixed(2)) + "</div></td>";
        }).join("") + "</tr>";
    }).join("");
  }
  document.getElementById("heat").addEventListener("mousemove", function (ev) {
    var c = ev.target.closest(".cell");
    if (!c) { hideTip(); return; }
    var t = state.data.tasks.find(function (x) { return x.id === c.dataset.t; });
    var e = state.data.entries.find(function (x) { return x.id === c.dataset.e; });
    showTip("<b>" + esc(t.title) + "</b>" + esc(e.model) + ": " + t.scores[e.id].toFixed(3) +
      '<br><span class="muted">Tier ' + t.tier + " · " + esc(t.difficulty) + " · " + esc(t.kind) + "</span>", ev);
  });
  document.getElementById("heat").addEventListener("mouseleave", hideTip);
  document.querySelectorAll(".chip").forEach(function (b) {
    b.addEventListener("click", function () {
      state.tier = b.dataset.tier;
      document.querySelectorAll(".chip").forEach(function (x) { x.setAttribute("aria-pressed", x === b); });
      drawHeat();
    });
  });
  var rz;
  addEventListener("resize", function () { clearTimeout(rz); rz = setTimeout(function () { if (state.data) drawChart(); }, 120); });
  new MutationObserver(drawHeat).observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });
  matchMedia("(prefers-color-scheme: dark)").addEventListener("change", drawHeat);

  // data/leaderboard.js sets window.LEADERBOARD (works from file://); fall back to fetching the JSON
  (window.LEADERBOARD ? Promise.resolve(window.LEADERBOARD)
    : fetch("data/leaderboard.json").then(function (r) { return r.json(); })).then(function (d) {
    state.data = d;
    document.getElementById("version").textContent = "v" + d.version;
    var up = document.getElementById("updated"); up.textContent = d.updated; up.setAttribute("datetime", d.updated);
    selectTrack(location.hash === "#track-2" ? "2" : "1");
    drawHeat();
  });
})();
