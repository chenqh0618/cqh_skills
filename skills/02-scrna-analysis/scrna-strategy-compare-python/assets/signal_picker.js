// Bundled into the offline viewer. Typing edits the query; only a confirmed choice changes the figure.
function createSignalPicker(input, list, choices, optionState, commit, emptyHint, search = {}) {
  let selected = null;
  let matches = [];
  let active = -1;
  input.disabled = choices.length === 0;
  input.placeholder = input.disabled ? emptyHint : '输入或选择';

  function confirm(choice) {
    commit(choice);
    input.select();
  }

  function close() {
    list.hidden = true;
    input.setAttribute('aria-expanded', 'false');
    input.removeAttribute('aria-activedescendant');
    input.value = selected ? selected.title : '';
    active = -1;
  }

  function highlight(index, scroll = false) {
    if (active >= 0) list.children[active].setAttribute('aria-selected', 'false');
    active = index;
    if (index < 0) {
      input.removeAttribute('aria-activedescendant');
      return;
    }
    const row = list.children[index];
    row.setAttribute('aria-selected', 'true');
    input.setAttribute('aria-activedescendant', row.id);
    if (scroll) row.scrollIntoView({block:'nearest'});
  }

  function open(query, suggest = false) {
    const needle = query.trim().toLowerCase();
    matches = search.match ? search.match(needle, query.trim()) : choices.filter(choice => choice.searchText.includes(needle));
    list.replaceChildren();
    active = -1;
    input.removeAttribute('aria-activedescendant');
    let first = -1;
    let exact = -1;
    matches.forEach((choice, index) => {
      const row = document.createElement('div');
      const {enabled, note} = optionState(choice);
      row.id = input.id + '-option-' + index;
      row.setAttribute('role', 'option');
      row.setAttribute('aria-selected', 'false');
      row.setAttribute('aria-disabled', String(!enabled));
      row.textContent = note ? choice.title + ' · ' + note : choice.title;
      if (enabled) {
        if (first < 0) first = index;
        if (exact < 0 && [choice.signal, choice.label].some(name => name.toLowerCase() === needle)) exact = index;
        row.addEventListener('click', () => confirm(choice));
      }
      list.appendChild(row);
    });
    if (!matches.length) {
      const empty = document.createElement('div');
      empty.setAttribute('role', 'option');
      empty.setAttribute('aria-disabled', 'true');
      empty.textContent = search.missingText || '无匹配项';
      list.appendChild(empty);
    }
    list.hidden = false;
    input.setAttribute('aria-expanded', 'true');
    if (needle && suggest) highlight(exact >= 0 ? exact : first);
  }

  function browse() {
    if (list.hidden && !input.disabled) {
      if (selected) input.select();
      open('');
    }
  }
  input.addEventListener('focus', browse);
  input.addEventListener('click', browse);
  input.addEventListener('input', () => {
    if (!input.value.trim() && search.clearOnEmpty) commit(null);
    else open(input.value, true);
  });
  input.addEventListener('blur', close);
  list.addEventListener('mousedown', event => event.preventDefault());
  input.addEventListener('keydown', event => {
    if (event.isComposing || event.keyCode === 229) return;
    if (event.key === 'Escape') {
      event.preventDefault();
      close();
    } else if (event.key === 'ArrowDown' || event.key === 'ArrowUp') {
      event.preventDefault();
      if (list.hidden) open('');
      const step = event.key === 'ArrowDown' ? 1 : -1;
      const start = active < 0 && step < 0 ? matches.length - 1 : active + step;
      for (let i = start; i >= 0 && i < matches.length; i += step) {
        if (list.children[i].getAttribute('aria-disabled') === 'false') {
          highlight(i, true);
          break;
        }
      }
    } else if (event.key === 'Enter') {
      event.preventDefault();
      if (list.hidden) browse();
      else if (active >= 0) confirm(matches[active]);
      else if (!matches.length && input.value.trim() && search.missingText)
        commit({title:input.value.trim(), missing:true});
      else if (selected && !input.value.trim()) commit(null);
    }
  });
  return function syncSelection(choice) {
    selected = choices.includes(choice) || (search.missingText && choice?.missing) ? choice : null;
    close();
  };
}
