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
  click() { this.emit('click'); }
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
const label = new Element('label'); controls.appendChild(label); label.appendChild(add('embedding','select'));
controls.appendChild(add('mode','select'));
for (const value of ['gene', 'module']) {
  const o = new Element('option'); o.value = value; selected('mode').appendChild(o);
}
selected('mode').value = 'gene';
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
assert.equal(selected('left-image').src, r1.views.UMAP.gene[0].path);
assert.equal(selected('right-image').src, r1.views.UMAP.cluster[0].path);
assert.equal(selected('left-image').hidden, false);
assert.equal(selected('right-image').hidden, false);
assert.equal(selected('left-page-label').hidden, false);

change('left-page', '1');
assert.equal(selected('left-image').src, r1.views.UMAP.gene[1].path);
change('mode', 'module');
assert.equal(selected('left-image').src, r1.views.UMAP.module[0].path);
assert.equal(selected('left-page-label').hidden, true);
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
assert.equal(selected('mode').options[0].disabled, true);
assert.equal(selected('left-image').src, r3.views.tSNE.module[0].path);

// Actual load-error handler clears the image and exposes actionable path text.
selected('left-image').onerror();
assert.equal(selected('left-image').hidden, true);
assert.equal(selected('left-error').hidden, false);
assert.ok(selected('left-error').textContent.includes(r3.views.tSNE.module[0].path));
change('mode','module');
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
selected('reset').click(); drain();
assert.equal(selected('branch-error').hidden, true);
assert.equal(selected('left-image').src, r1.views.UMAP.gene[0].path);
assert.equal(selected('right-image').src, r1.views.UMAP.cluster[0].path);
console.log('PASS actual viewer initialization, parameter/mode/embedding/page switches, sparse combinations, failed record, load error, zoom, reset');
