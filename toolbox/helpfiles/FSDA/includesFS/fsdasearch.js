/* FSDA documentation: local search, no external services.
   Needs FSDA_SEARCH_INDEX (from fsdasearch_index.js): array of [file, title, description]. */
(function () {
  "use strict";
  var MAX = 12;

  function addStyles() {
    if (document.getElementById("fsda-search-style")) return;
    var css =
      ".fsda-search{position:relative;max-width:420px;margin:8px 0 8px auto;font-family:Arial,Helvetica,sans-serif}" +
      ".fsda-search input{width:100%;box-sizing:border-box;font-size:15px;padding:7px 10px;border:1px solid #bbb;border-radius:4px}" +
      ".fsda-search input:focus{outline:2px solid #0076a8;outline-offset:1px}" +
      ".fsda-search ul{position:absolute;z-index:1000;left:0;right:0;top:100%;margin:2px 0 0;padding:0;list-style:none;background:#fff;border:1px solid #bbb;border-radius:4px;box-shadow:0 4px 12px rgba(0,0,0,.15);max-height:420px;overflow-y:auto;text-align:left}" +
      ".fsda-search li a{display:block;padding:7px 10px;color:#004b87;text-decoration:none;border-bottom:1px solid #eee}" +
      ".fsda-search li a:hover,.fsda-search li a.on{background:#eef4fa}" +
      ".fsda-search li a span{display:block;color:#555;font-size:12px;line-height:1.35;margin-top:2px}" +
      ".fsda-search .none{padding:8px 10px;color:#555;font-size:13px}" +
      ".fsda-search .sr{position:absolute;width:1px;height:1px;overflow:hidden;clip:rect(0 0 0 0)}";
    var s = document.createElement("style");
    s.id = "fsda-search-style";
    s.appendChild(document.createTextNode(css));
    document.head.appendChild(s);
  }

  function norm(t) { return (t || "").toLowerCase(); }

  function search(q) {
    var idx = window.FSDA_SEARCH_INDEX || [], res = [], i, e, name, title, desc, score;
    q = norm(q).trim();
    if (q.length < 2) return res;
    var words = q.split(/\s+/);
    for (i = 0; i < idx.length; i++) {
      e = idx[i];
      name = norm(e[0].replace(/\.html$/, ""));
      title = norm(e[1]);
      desc = norm(e[2]);
      score = 0;
      if (name === q || title === q) score += 100;
      else if (name.indexOf(q) === 0 || title.indexOf(q) === 0) score += 50;
      else if (name.indexOf(q) > -1 || title.indexOf(q) > -1) score += 25;
      var all = true;
      for (var w = 0; w < words.length; w++) {
        if (title.indexOf(words[w]) > -1 || name.indexOf(words[w]) > -1) score += 6;
        else if (desc.indexOf(words[w]) > -1) score += 2;
        else all = false;
      }
      if (all && score > 0) res.push([score, e]);
    }
    res.sort(function (a, b) { return b[0] - a[0] || a[1][1].localeCompare(b[1][1]); });
    return res.slice(0, MAX).map(function (r) { return r[1]; });
  }

  function build(box, n) {
    box.innerHTML = "";
    var label = document.createElement("label");
    label.className = "sr";
    label.setAttribute("for", "fsda-q-" + n);
    label.textContent = "Search the FSDA documentation";
    var input = document.createElement("input");
    input.type = "search";
    input.id = "fsda-q-" + n;
    input.placeholder = "Search FSDA documentation";
    input.autocomplete = "off";
    input.setAttribute("aria-controls", "fsda-r-" + n);
    var list = document.createElement("ul");
    list.id = "fsda-r-" + n;
    list.hidden = true;
    box.appendChild(label); box.appendChild(input); box.appendChild(list);
    var cur = -1;

    function render() {
      var found = search(input.value);
      list.innerHTML = ""; cur = -1;
      if (input.value.trim().length < 2) { list.hidden = true; return; }
      if (!found.length) {
        var li = document.createElement("li"); li.className = "none"; li.textContent = "No pages found";
        list.appendChild(li);
      }
      found.forEach(function (e) {
        var li = document.createElement("li"), a = document.createElement("a"), s = document.createElement("span");
        a.href = e[0]; a.textContent = e[1]; s.textContent = e[2];
        a.appendChild(s); li.appendChild(a); list.appendChild(li);
      });
      list.hidden = false;
    }
    function move(d) {
      var links = list.querySelectorAll("a");
      if (!links.length) return;
      if (cur > -1) links[cur].classList.remove("on");
      cur = (cur + d + links.length) % links.length;
      links[cur].classList.add("on");
      links[cur].scrollIntoView({ block: "nearest" });
    }
    input.addEventListener("input", render);
    input.addEventListener("keydown", function (ev) {
      if (ev.key === "ArrowDown") { ev.preventDefault(); move(1); }
      else if (ev.key === "ArrowUp") { ev.preventDefault(); move(-1); }
      else if (ev.key === "Enter") {
        var links = list.querySelectorAll("a");
        if (links.length) { ev.preventDefault(); window.location.href = links[cur > -1 ? cur : 0].getAttribute("href"); }
      } else if (ev.key === "Escape") { list.hidden = true; }
    });
    document.addEventListener("click", function (ev) { if (!box.contains(ev.target)) list.hidden = true; });
  }

  function init() {
    addStyles();
    var boxes = document.querySelectorAll(".fsda-search");
    for (var i = 0; i < boxes.length; i++) build(boxes[i], i);
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
