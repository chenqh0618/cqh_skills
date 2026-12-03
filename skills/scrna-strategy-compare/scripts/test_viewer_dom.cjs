// Executes the generated viewer script against a small DOM/event harness.
// Tests actual initialization and event handlers; this is not browser rendering.
'use strict';
const fs = require('node:fs');
const vm = require('node:vm');
const assert = require('node:assert/strict');
const bundle = JSON.parse(fs.readFileSync(process.argv[2], 'utf8'));
const data = JSON.parse(bundle.data);
const elements = new Map();
const imageEvents = [];

class Element {
  constructor(tag) {
    this.tagName = tag; this.children = []; this.events = {}; this.attributes = {};
    this.hidden = false; this.disabled = false; this.textContent = ''; this.value = '';
    const classes = new Set();
    this.classList = {remove: x => classes.delete(x), toggle: x => {
      if (classes.has(x)) { classes.delete(x); return false; } classes.add(x); return true;
    }};
  }
  set id(value) { this._id = value; elements.set(value, this); }
  get id() { return this._id; }
  get options() { return this.children.filter(x => x.tagName === 'option'); }
  appendChild(child) { this.children.push(child); child.parentElement = this; return child; }
  insertBefore(child, ref) {
    const at = this.children.indexOf(ref); assert.ok(at >= 0, 'reference child must exist');
    this.children.splice(at, 0, child); child.parentElement = this;
  }
  replaceChildren() { this.children = []; this.value = ''; }
  setAttribute(key, value) { this.attributes[key] = value; }
  getAttribute(key) { return this.attributes[key] ?? null; }
  removeAttribute(key) { delete this.attributes[key]; }
  addEventListener(type, callback) { (this.events[type] ??= []).push(callback); }
  emit(type, extra = {}) { for (const f of this.events[type] || []) f({target:this, preventDefault(){}, ...extra}); }
  click() { if (!this.disabled) this.emit('click'); }
  select() { this.selectionStart = 0; this.selectionEnd = this.value.length; }
  scrollIntoView() {}
  showModal() { this.open = true; }
  close() { this.open = false; }
  set src(value) {
    assert.equal(typeof value, 'string', 'image URL must be a real string');
    assert.ok(value.length > 0, 'image URL must not be empty');
    this.attributes.src = value;
    imageEvents.push(() => { if (this.attributes.src === value && this.onload) this.onload(); });
  }
  get src() { return this.attributes.src || ''; }
}

function add(id, tag = 'div') { const e = new Element(tag); e.id = id; return e; }
function drain() { while (imageEvents.length) imageEvents.shift()(); }
function change(id, value) { const e = elements.get(id); e.value = value; e.emit('change'); drain(); }
function selected(id) { return elements.get(id); }

add('viewer-data').textContent = bundle.data;
['title','description','notes','status','branch-error','left-title','zoom-title','zoom-area'].forEach(x => add(x));
const controls = add('controls');
add('rank-metric','select'); add('f1-result');
for (const group of ['gene', 'module', 'identity']) {
  add(group+'-search', 'input');
  add(group+'-options').hidden = true;
}
function filter(group, query) {
  const input = selected(group+'-search');
  assert.ok(!input.disabled);
  input.value = query; input.emit('input');
  return selected(group+'-options').children;
}
function key(group, value) {
  selected(group+'-search').emit('keydown', {key:value}); drain();
}
function choose(group, query) {
  filter(group, query);
  key(group, 'Enter');
}
const label = new Element('label'); controls.appendChild(label); label.appendChild(add('embedding','select'));
controls.appendChild(add('mode','div'));
const modeButton = value => selected('mode').children.find(b => b.value === value);
function press(button) { button.click(); drain(); }
function pickMode(value) {
  press(modeButton(value));
  assert.deepEqual(selected('mode').children.filter(b=>b.getAttribute('aria-pressed')==='true').map(b=>b.value),[value]);
}
for (const value of bundle.modes) {
  const button = new Element('button'); button.value = value; selected('mode').appendChild(button);
}
add('left-prev','button'); add('left-next','button');
controls.appendChild(add('reset', 'button'));
for (const side of ['left','right']) {
  for (const suffix of ['loading','error','caption','page-label','source']) add(side+'-'+suffix);
  add(side+'-page', 'select'); add(side+'-image', 'img');
}
add('zoom', 'dialog'); add('zoom-image', 'img'); add('zoom-size', 'button'); add('zoom-close', 'button');
const document = {
  getElementById(id) { const e = elements.get(id); assert.ok(e, 'missing DOM id '+id); return e; },
  createElement(tag) { return new Element(tag); },
};

// Compiling/executing actual JS catches invalid hyphenated property access too.
new vm.Script(bundle.runtime).runInNewContext({document, Map, JSON});
drain();
const r1 = data.records[0], r2 = data.records[1], r3 = data.records[2];
if (data.celltypes) {
  const multi = data.celltypes.length > 1;
  assert.equal(modeButton('cellclass_identity').hidden, false);
  assert.equal(modeButton('celltype_identity').hidden, !multi);
  pickMode('cellclass_identity');
  assert.equal(selected('left-image').src, r1.views.UMAP.cellclass_identity[0].path);
  change('embedding', 'tSNE');
  assert.equal(selected('left-image').src, r1.views.tSNE.cellclass_identity[0].path);
  assert.equal(selected('right-image').src, r1.views.tSNE.cluster[0].path);
  if (multi) {
    pickMode('celltype_identity');
    press(selected('left-next'));
    assert.equal(selected('left-image').src, r1.views.tSNE.celltype_identity[1].path);
    change('axis-0', 'RPCA');
    assert.equal(selected('left-image').src, r2.views.tSNE.celltype_identity[0].path);
    assert.equal(selected('right-image').src, r2.views.tSNE.cluster[0].path);
    pickMode('module');
    const gap = r2.views.tSNE.module.findIndex(p => p.reason);
    change('left-page', String(gap));
    assert.equal(selected('left-image').getAttribute('src'), null);
    assert.ok(selected('left-source').hidden);
    assert.equal(selected('left-error').textContent, r2.views.tSNE.module[gap].reason);
    assert.ok(selected('left-page').options[gap].textContent.includes('Club'));
    assert.equal(selected('left-page-label').hidden, false);
    assert.equal(selected('right-image').src, r2.views.tSNE.cluster[0].path);
    press(selected('left-prev'));
    assert.equal(selected('left-image').src, r2.views.tSNE.module[gap-1].path);
  }
  choose('gene', 'hArE');
  assert.equal(selected('left-image').src, r2.views.tSNE.gene[1].path);
  assert.equal(selected('right-image').src, r2.views.tSNE.cluster[1].path);
  change('rank-metric', 'knn');
  choose('module', 'MATUR');
  for (const embedding of ['tSNE', 'UMAP']) {
    change('embedding', embedding);
    const typed = r1.views[embedding].module.find(p => p.celltypes.includes('AT2'));
    assert.equal(selected('left-image').src, typed.path);
    assert.equal(selected('right-image').src, r1.views[embedding].cluster[0].path);
  }
  assert.equal(selected('gene-search').value, '');
  const before = selected('left-image').src;
  const dupes = filter('identity', 'shared_id');
  assert.equal(dupes.length, multi ? 2 : 1);
  assert.equal(selected('left-image').src, before);
  key('identity', 'Escape');
  assert.equal(selected('identity-search').value, '');
  assert.ok(selected('identity-options').hidden);
  choose('identity', 'stRoMal');
  assert.equal(selected('module-search').value, '');
  assert.equal(selected('axis-0').value, 'PCA');
  assert.ok(selected('f1-result').textContent.includes('仅展示'));
  assert.equal(selected('left-image').src, r1.views.UMAP.cellclass_identity[1].path);
  change('embedding', 'tSNE');
  assert.equal(selected('left-image').src, r1.views.tSNE.cellclass_identity[0].path);
  choose('identity', 'one_view');
  assert.equal(selected('left-image').getAttribute('src'), null);
  assert.ok(selected('left-error').textContent.includes('未登记'));
  assert.equal(selected('right-image').src, r1.views.tSNE.cluster[0].path);
  const options = filter('identity', 'shared identity');
  press(options.find(row => row.textContent.startsWith('cellclass')));
  change('rank-metric', 'f1');
  assert.equal(selected('left-image').src, r2.views.tSNE.cellclass_identity[1].path);
  assert.equal(selected('right-image').src, r2.views.tSNE.cluster[1].path);
  assert.ok(selected('f1-result').textContent.includes('0.750'));
  if (multi) {
    filter('identity', 'shared_id');
    key('identity', 'ArrowDown'); key('identity', 'Enter');
    assert.ok(selected('identity-search').value.startsWith('celltype'));
    assert.equal(selected('axis-0').value, 'RPCA');
    change('rank-metric', 'knn');
    assert.equal(selected('axis-0').value, 'PCA');
    assert.ok(selected('f1-result').textContent.includes('0.800'));
    assert.equal(selected('left-image').src, r1.views.tSNE.celltype_identity.find(p=>p.signals.includes('shared_id')).path);
  }
  const committed = selected('identity-search').value;
  assert.equal(filter('identity','abcdefg')[0].textContent, '无匹配项');
  key('identity','Enter');
  selected('identity-search').emit('blur');
  assert.equal(selected('identity-search').value, committed);
  console.log('PASS identity ranking and browsing, keyboard search, missing evidence and shared labels');
  return;
}
assert.ok(modeButton('celltype_identity').hidden && modeButton('cellclass_identity').hidden);
assert.equal(selected('left-image').src, r1.views.UMAP.gene[0].path);
assert.equal(selected('right-image').src, r1.views.UMAP.cluster[0].path);
assert.equal(selected('gene-search').disabled,!(data.f1_targets || data.knn_targets));
assert.ok(selected('identity-search').disabled);
assert.equal(selected('rank-metric').disabled,!(data.f1_targets && data.knn_targets));
if (data.knn_targets) {
  const note=selected('f1-result');
  if(data.f1_targets) {
    choose('gene','Ager');change('rank-metric','knn');
  } else {choose('gene','Ager');}
  assert.equal(selected('gene-search').value,'Ager');assert.equal(selected('axis-1').value,'25');
  assert.equal(selected('left-image').src,r2.views.UMAP.gene[0].path);
  assert.ok(note.textContent.includes('局部纯度 0.600') && note.textContent.includes('随机基线 0.110') && !note.textContent.includes('resolution'));
  if(data.f1_targets) {
    change('rank-metric','f1');assert.equal(selected('axis-1').value,'15');
    choose('module','AT1_mature');
    const left=selected('left-image').src,right=selected('right-image').src;
    change('rank-metric','knn');assert.ok(note.textContent.includes('高信号细胞不足'));
    assert.equal(selected('left-image').src,left);assert.equal(selected('right-image').src,right);
    change('rank-metric','f1');assert.equal(selected('module-search').value,'Mature AT1 (AT1_mature)');
  }
  press(selected('reset'));assert.equal(selected('rank-metric').value,data.f1_targets ? 'f1':'knn');
}
if (data.f1_targets) {
  const chooser=selected('module-search'), note=selected('f1-result');
  assert.equal(filter('gene','Absent')[0].getAttribute('aria-disabled'),'true');
  choose('gene','AgEr');
  assert.equal(selected('left-image').src,r1.views.UMAP.gene[1].path);
  assert.ok(!note.hidden && note.textContent.includes('簇 3 · F1 0.625') && note.textContent.includes('2 个分支'));
  change('embedding','tSNE');
  assert.equal(selected('left-image').src,r1.views.tSNE.gene[0].path);
  assert.equal(selected('gene-search').value,'Ager');
  choose('module','Mature AT1');
  assert.equal(selected('embedding').value,'UMAP');
  assert.equal(selected('axis-1').value,'25');
  assert.equal(selected('left-image').src,r2.views.UMAP.module[1].path);
  assert.equal(selected('right-image').src,r2.views.UMAP.cluster[0].path);
  press(selected('left-prev'));assert.ok(note.hidden);assert.equal(chooser.value,'');
  choose('module','AT1_mature');choose('module','');
  assert.ok(note.hidden);assert.equal(selected('left-page').value,'1');
  choose('gene','Ager');pickMode('technical');assert.ok(note.hidden);
  choose('gene','Ager');change('left-page','0');assert.ok(note.hidden);
  choose('gene','Ager');change('axis-1','25');assert.ok(note.hidden);
  choose('module','AT1_mature');press(selected('reset'));
  assert.ok(note.hidden);assert.equal(chooser.value,'');
}
assert.equal(selected('left-image').hidden, false);
assert.equal(selected('right-image').hidden, false);
assert.equal(selected('left-page-label').hidden, false);

for (const kind of ['technical','metadata']) {
  pickMode(kind);
  assert.equal(selected('left-image').src,r1.views.UMAP[kind][0].path);
  assert.equal(selected('right-image').src,r1.views.UMAP.cluster[0].path);
}
change('embedding','tSNE');
assert.equal(selected('left-image').src,r1.views.tSNE.metadata[0].path);
change('axis-1','25');
assert.equal(modeButton('gene').getAttribute('aria-pressed'),'true');
assert.equal(modeButton('technical').disabled,true);
selected('reset').click(); drain();
assert.equal(selected('left-prev').disabled,true);
assert.equal(selected('left-next').disabled,false);
press(selected('left-next'));
assert.equal(selected('left-page').value,'1');
assert.equal(selected('left-image').src,r1.views.UMAP.gene[1].path);
assert.equal(selected('left-next').disabled,true);
assert.equal(selected('left-prev').disabled,false);
pickMode('gene');
assert.equal(selected('left-page').value,'1');
press(selected('left-prev'));
assert.equal(selected('left-image').src,r1.views.UMAP.gene[0].path);
assert.equal(selected('right-image').src,r1.views.UMAP.cluster[0].path);
change('left-page', '1');
assert.equal(selected('left-next').disabled,true);
assert.equal(selected('left-image').src, r1.views.UMAP.gene[1].path);
pickMode('module');
assert.equal(selected('left-image').src, r1.views.UMAP.module[0].path);
assert.equal(selected('left-page-label').hidden, true);
assert.ok(selected('left-prev').disabled && selected('left-next').disabled);
assert.equal(selected('right-image').src, r1.views.UMAP.cluster[0].path);
change('right-page', '1');
assert.equal(selected('right-image').src, r1.views.UMAP.cluster[1].path);

change('embedding', 'tSNE');
assert.equal(selected('left-image').src, r1.views.tSNE.module[0].path);
assert.equal(selected('right-image').src, r1.views.tSNE.cluster[0].path);

change('axis-1', '25');
assert.equal(selected('axis-2').value, '0.6');
assert.deepEqual(selected('embedding').options.map(o=>o.value), ['UMAP']);
assert.equal(selected('left-image').src, r2.views.UMAP.module[0].path);
assert.equal(selected('right-image').src, r2.views.UMAP.cluster[0].path);

change('axis-0', 'SCT');
assert.equal(selected('embedding').value, 'tSNE');
assert.equal(modeButton('gene').disabled, true);
assert.equal(selected('left-image').src, r3.views.tSNE.module[0].path);

// Actual load-error handler clears the image and exposes actionable path text.
selected('left-image').onerror();
assert.equal(selected('left-image').hidden, true);
assert.equal(selected('left-error').hidden, false);
assert.ok(selected('left-error').textContent.includes(r3.views.tSNE.module[0].path));
pickMode('module');
assert.equal(selected('left-image').hidden, false);
assert.equal(selected('left-error').hidden, true);
selected('left-image').click();
assert.equal(selected('zoom').open, true);
assert.equal(selected('zoom-image').src, r3.views.tSNE.module[0].path);
selected('zoom-close').click(); assert.equal(selected('zoom').open,false);

change('axis-1','15');
assert.equal(selected('axis-2').value, '0.25');
assert.equal(selected('branch-error').hidden, false);
assert.ok(selected('branch-error').textContent.includes('Too few cells'));
assert.equal(selected('left-image').getAttribute('src'), null);
assert.equal(selected('right-image').getAttribute('src'), null);
assert.equal(selected('embedding').disabled, true);
assert.ok(selected('mode').children.every(b=>b.disabled && b.getAttribute('aria-pressed')==='false'));
assert.ok(selected('left-page-label').hidden && selected('left-prev').disabled && selected('left-next').disabled);
selected('reset').click(); drain();
assert.equal(selected('branch-error').hidden, true);
assert.equal(selected('left-image').src, r1.views.UMAP.gene[0].path);
assert.equal(selected('right-image').src, r1.views.UMAP.cluster[0].path);
console.log('PASS actual viewer initialization, parameter/mode/embedding/page switches, sparse combinations, failed record, load error, zoom, reset');
