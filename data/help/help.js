(function(){
  var H = window.DEXHELP, QUIET = ['figstyle', 'figsize', 'topsets', 'literature'], WAIT = 450, pop, timer, hideTimer, pinned = false, current = null, on = true;
  try { on = localStorage.getItem('dexHelp') !== 'off'; } catch (e) {}
  function norm(s){ return (s || '').replace(/\u00a0/g, ' ').replace(/\s+/g, ' ').replace(/[:.]$/, '').trim().toLowerCase(); }
  function byText(s){
    var n = norm(s); if (!n || n.length > 120) return null;
    var tries = [n, n.replace(/ \(.*$/, ''), n.replace(/:.*$/, ''), n.replace(/ [≤≥<>]=?.*$/, '')];
    for (var i = 0; i < tries.length; i++) if (Object.prototype.hasOwnProperty.call(H.text, tries[i])) return H.text[tries[i]];
    return null;
  }
  function byId(id){ // exact id, or a group of controls such as *_base_size
    if (!id) return null; if (H.inputs[id]) return H.inputs[id];
    var best = null; Object.keys(H.suffix).forEach(function(k){ var s = k.slice(1); if (id.slice(-s.length) === s && (!best || s.length > best.length)) best = s; });
    return best ? H.suffix['*' + best] : null;
  }
  function own(el){ // text of an element without the icon
    var s = ''; el.childNodes.forEach(function(c){ if (!(c.classList && c.classList.contains('dex-q'))) s += c.textContent; }); return s;
  }
  function labelHelp(l){
    var id = l.getAttribute('for'), box = l.closest('.shiny-input-container');
    if (!id && box) { var c = box.querySelector('input,select,textarea'); id = box.id || (c && (c.id || c.name)); }
    if (id) id = id.replace(/-selectized$/, '').replace(/-label$/, '');
    return byId(id) || byText(own(l));
  }
  // which explanation belongs to the element under the pointer?
  function find(t){
    if (!t || !t.closest || t.closest('#dex-pop')) return null;
    var e;
    if ((e = t.closest('[data-help]'))) return [e.getAttribute('data-help'), e];
    if ((e = t.closest('.selectize-dropdown .option, .selectize-dropdown .optgroup-header, .selectize-input .item'))) return [byText(e.textContent), e];
    if ((e = t.closest('table.dataTable th'))) return [byText(e.textContent), e];
    if ((e = t.closest('.radio label, .checkbox label, .radio-inline, .checkbox-inline'))) {
      var i = e.querySelector('input'); return [byText(own(e)) || (i && i.type === 'checkbox' && byId(i.id)) || null, e]; }
    if ((e = t.closest('label'))) return [labelHelp(e), e];
    if ((e = t.closest('h4, h5, summary, .nav-tabs li a, .dropdown-menu li a, strong, button.action-button'))) return [byText(own(e)), e];
    return null;
  }
  function node(tag, cls, text){ var n = document.createElement(tag); if (cls) n.className = cls; if (text) n.textContent = text; return n; }
  function refs(t){
    if (!t.r.length) return null;
    var u = node('ul', 'dex-refs');
    t.r.forEach(function(k){ var r = H.refs[k]; if (!r) return; var li = node('li'), a = node('a', '', r.title);
      a.href = 'https://doi.org/' + r.doi; a.target = '_blank'; a.rel = 'noopener';
      li.appendChild(document.createTextNode(r.authors + ' (' + r.year + '). ')); li.appendChild(a); li.appendChild(document.createTextNode('. ' + r.journal + '.')); u.appendChild(li); });
    return u;
  }
  function body(t, box, full){
    box.appendChild(node('p', '', t.s)); if (!full) return;
    function sec(h, x, cls){ if (!x) return; box.appendChild(node('div', 'dex-sec', h)); box.appendChild(node('div', cls, x)); }
    sec('What it means', t.d); sec('Example', t.e, 'dex-ex'); sec('Watch out', t.w, 'dex-w');
    var u = refs(t); if (u) { box.appendChild(node('div', 'dex-sec', 'Further reading')); box.appendChild(u); }
  }
  function place(a){
    var r = a.getBoundingClientRect ? a.getBoundingClientRect() : a, w = pop.offsetWidth, h = pop.offsetHeight, W = window.innerWidth, V = window.innerHeight;
    var x = Math.min(Math.max(8, r.left), W - w - 8), y = r.bottom + 6;
    if (y + h > V - 8) y = r.top - h - 6;
    if (y < 8) { y = Math.max(8, Math.min(r.top, V - h - 8)); x = r.right + 10 + w < W ? r.right + 10 : Math.max(8, r.left - w - 10); }
    pop.style.left = x + 'px'; pop.style.top = y + 'px';
  }
  function show(id, a, full){
    var t = H.terms[id]; if (!t) return; clearTimeout(timer); clearTimeout(hideTimer);   // a timer left from the last hover must not close this one
    if (!pop) { pop = node('div'); pop.id = 'dex-pop'; pop.setAttribute('role', 'dialog'); document.body.appendChild(pop);
      pop.addEventListener('mouseenter', function(){ clearTimeout(hideTimer); }); pop.addEventListener('mouseleave', later); }
    current = {id: id, rect: a.getBoundingClientRect(), a: a}; pinned = !!full;
    pop.innerHTML = ''; pop.className = 'open' + (full ? ' full' : ''); pop.setAttribute('aria-label', t.title);
    var hd = node('div', 'hd'), x = node('button', 'x', '\u00d7'), bd = node('div', 'bd'); x.type = 'button'; x.setAttribute('aria-label', 'Close'); x.onclick = hide;
    hd.appendChild(node('b', '', t.title)); hd.appendChild(x); pop.appendChild(hd); body(t, bd, full);
    if (!full) { var m = node('button', 'more', 'Read more: example and papers'); m.type = 'button'; m.onclick = function(){ show(id, {getBoundingClientRect: function(){ return current.rect; }}, true); }; bd.appendChild(m); }
    pop.appendChild(bd); place(current.rect);
  }
  function hide(){ clearTimeout(timer); clearTimeout(hideTimer); pinned = false; current = null; if (pop) pop.className = ''; }
  function later(){ clearTimeout(hideTimer); if (!pinned) hideTimer = setTimeout(hide, 280); }

  document.addEventListener('mouseover', function(ev){
    if (!on || pinned) return;
    var f = find(ev.target); clearTimeout(timer);
    if (!f || !f[0]) { if (!(ev.target.closest && ev.target.closest('#dex-pop'))) later(); return; }
    if (current && current.id === f[0] && pop.className) { clearTimeout(hideTimer); return; }
    timer = setTimeout(function(){ if (document.contains(f[1])) { clearTimeout(hideTimer); show(f[0], f[1], false); } }, WAIT);
  });
  document.addEventListener('mousedown', function(ev){ clearTimeout(timer); if (pop && !pop.contains(ev.target) && !(ev.target.closest && ev.target.closest('.dex-q'))) hide(); }, true);
  document.addEventListener('scroll', function(ev){ if (pop && !pop.contains(ev.target)) { clearTimeout(timer); if (!pinned) hide(); } }, true);
  document.addEventListener('keydown', function(ev){
    if (ev.key === 'Escape') return hide();
    if ((ev.key === 'Enter' || ev.key === ' ') && ev.target.classList && ev.target.classList.contains('dex-q')) { ev.preventDefault(); ev.target.click(); } });
  document.addEventListener('click', function(ev){ // the icon opens the full text, also on touch screens
    var q = ev.target.closest && ev.target.closest('.dex-q'); if (!q) return;
    ev.preventDefault(); ev.stopPropagation(); clearTimeout(timer); show(q.getAttribute('data-help'), q, true); }, true);

  function icon(id){ var q = node('span', 'dex-q', '?'); q.setAttribute('role', 'button'); q.tabIndex = 0; q.setAttribute('data-help', id); q.setAttribute('aria-label', 'Explain ' + H.terms[id].title); return q; }
  function decorate(){
    document.querySelectorAll('.shiny-input-container > label:not([data-dex]), .shiny-input-container > .control-label:not([data-dex]), h4:not([data-dex]), .checkbox label:not([data-dex])').forEach(function(l){
      if (l.closest('#dex-pop, #dex-glossary')) return; l.setAttribute('data-dex', '1');
      var c = l.closest('.checkbox'), i = c && l.querySelector('input'), id = c ? (i && byId(i.id)) : l.tagName === 'H4' ? byText(own(l)) : labelHelp(l);
      if (!id || !H.terms[id] || !own(l).trim()) return; l.classList.add('dex-term'); if (QUIET.indexOf(id) < 0) l.appendChild(icon(id)); });
    document.querySelectorAll('table.dataTable th:not([data-dex])').forEach(function(th){ if (!th.textContent.trim()) return; th.setAttribute('data-dex', '1'); if (byText(th.textContent)) th.classList.add('dex-term'); });
  }
  function glossary(){
    var g = document.getElementById('dex-glossary'), s = document.getElementById('dex-search'); if (!g || g.childNodes.length) return;
    H.groups.forEach(function(gr){ var h = node('h5', '', gr), box = node('div'); box.appendChild(h); var ids = Object.keys(H.terms).filter(function(k){ return H.terms[k].group === gr; });
      ids.forEach(function(k){ var t = H.terms[k], d = node('details'), m = node('summary'); m.appendChild(node('strong', '', t.title)); d.appendChild(m); var b = node('div', 'ctl-block'); body(t, b, true); d.appendChild(b);
        d.setAttribute('data-find', norm([t.title, t.s, t.d, t.e].join(' '))); d.id = 'dex-g-' + k; box.appendChild(d); }); g.appendChild(box); });
    s.addEventListener('input', function(){ var q = norm(s.value); g.querySelectorAll('details').forEach(function(d){ var hit = !q || q.split(' ').every(function(w){ return d.getAttribute('data-find').indexOf(w) >= 0; }); d.style.display = hit ? '' : 'none'; });
      Array.prototype.forEach.call(g.children, function(b){ b.style.display = Array.prototype.some.call(b.querySelectorAll('details'), function(d){ return d.style.display !== 'none'; }) ? '' : 'none'; }); });
  }
  function start(){
    decorate(); glossary(); var w; new MutationObserver(function(){ clearTimeout(w); w = setTimeout(decorate, 250); }).observe(document.body, {childList: true, subtree: true});
    var b = document.getElementById('dex-onoff'); if (b) { var lab = function(){ b.textContent = 'Explanations on hover: ' + (on ? 'on' : 'off'); b.setAttribute('aria-pressed', on); }; lab(); b.onclick = function(){ on = !on; try { localStorage.setItem('dexHelp', on ? 'on' : 'off'); } catch (e) {} lab(); if (!on) hide(); }; }
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', start); else start();
})();
