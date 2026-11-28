document.querySelectorAll('div.sourceCode').forEach(block => {
  const code = block.querySelector('code');
  if (!code) return;
  const button = document.createElement('button');
  button.className = 'copy-code'; button.type = 'button'; button.textContent = 'Copy';
  button.setAttribute('aria-label', 'Copy code to clipboard');
  button.addEventListener('click', async () => {
    try { await navigator.clipboard.writeText(code.innerText); button.textContent = 'Copied'; }
    catch { button.textContent = 'Select code to copy'; }
    setTimeout(() => { button.textContent = 'Copy'; }, 2000);
  });
  block.append(button);
});
// A link to an anchor inside a folded proof or optional block opens the fold first.
function revealTarget() {
  const id = decodeURIComponent(location.hash.slice(1));
  const target = id && document.getElementById(id);
  if (!target) return;
  let opened = false;
  for (let fold = target.closest('details'); fold; fold = fold.parentElement.closest('details')) {
    if (!fold.open) { fold.open = true; opened = true; }
  }
  if (opened) target.scrollIntoView();
}
revealTarget();
addEventListener('hashchange', revealTarget);
document.addEventListener('click', event => {
  const link = event.target.closest('a[href*="#"]');
  if (link && link.hash === location.hash && link.pathname === location.pathname) setTimeout(revealTarget);
});
// Print proofs, optional blocks, and references in full, then restore what the reader had folded.
let foldedForPrint = [];
addEventListener('beforeprint', () => {
  foldedForPrint = [...document.querySelectorAll('details.proof-fold:not([open]), details.callout-fold:not([open]), details.refs-fold:not([open])')];
  foldedForPrint.forEach(fold => { fold.open = true; });
});
addEventListener('afterprint', () => {
  foldedForPrint.forEach(fold => { fold.open = false; });
  foldedForPrint = [];
});
// Citation previews. Hovering a citation numeral, focusing it from the keyboard, or tapping it shows the full
// reference (and any cited section or pages) in a card placed right after the numeral, so Tab reaches the card's links and then moves on.
// A mouse click, Enter, or a second tap follows the link to the list; Escape or a tap elsewhere closes the card.
if (document.getElementById('refs')) {
  const preview = document.createElement('span');
  preview.className = 'cite-preview'; preview.id = 'cite-preview'; preview.hidden = true;
  let owner = null, timer = 0, pointer = 'mouse', quiet = null;
  const citationAt = node => {
    const link = node instanceof Element && node.closest('a[href^="#ref-"]');
    return link && link.parentElement.matches('.cite-sup') && !preview.contains(link) ? link : null;
  };
  const place = () => {
    if (!owner) return;
    const box = owner.getClientRects()[0] || owner.getBoundingClientRect();
    if (box.bottom < 0 || box.top > innerHeight) { close(); return; }
    const width = Math.min(440, innerWidth - 24);
    preview.style.width = width + 'px';
    const left = Math.min(Math.max(12, box.left + box.width / 2 - width / 2), innerWidth - width - 12);
    const height = preview.offsetHeight;
    const above = box.bottom + 8 + height > innerHeight - 8 && box.top - height - 8 > 8;
    preview.style.left = left + 'px';
    preview.style.top = (above ? box.top - height - 8 : box.bottom + 8) + 'px';
  };
  function open(link) {
    clearTimeout(timer);
    if (owner === link) return;
    const entry = document.getElementById(decodeURIComponent(link.hash.slice(1)));
    if (!entry) return;
    close();
    const text = entry.cloneNode(true);
    text.querySelectorAll('.ref-backlinks, [id]').forEach(node => node.classList.contains('ref-backlinks') ? node.remove() : node.removeAttribute('id'));
    const jump = document.createElement('a');
    jump.className = 'cite-preview-jump'; jump.href = link.hash; jump.textContent = 'Show in references';
    const extra = [];
    if (link.dataset.locator) {
      const where = document.createElement('span');
      where.className = 'cite-preview-locator'; where.textContent = 'Cited here: ' + link.dataset.locator;
      extra.push(where);
    }
    preview.replaceChildren(...text.childNodes, ...extra, jump);
    link.after(preview);
    preview.hidden = false; owner = link;
    link.setAttribute('aria-describedby', preview.id);
    place();
  }
  function close() {
    clearTimeout(timer);
    if (!owner) return;
    owner.removeAttribute('aria-describedby');
    preview.hidden = true; owner = null;
  }
  document.addEventListener('pointerover', event => {
    if (event.pointerType !== 'mouse') return;
    const link = citationAt(event.target);
    if (link) { clearTimeout(timer); timer = setTimeout(() => open(link), owner ? 0 : 150); }
    else if (preview.contains(event.target)) clearTimeout(timer);
  });
  document.addEventListener('pointerout', event => {
    if (event.pointerType !== 'mouse' || !(citationAt(event.target) || preview.contains(event.target))) return;
    const next = event.relatedTarget;
    if (next && (preview.contains(next) || (owner && owner.contains(next)))) return;
    clearTimeout(timer); timer = setTimeout(close, 300);
  });
  document.addEventListener('focusin', event => {
    const link = citationAt(event.target);
    if (link && link !== quiet && link.matches(':focus-visible')) open(link);
    else if (owner && event.target !== owner && !preview.contains(event.target)) close();
  });
  document.addEventListener('pointerdown', event => {
    pointer = event.pointerType;
    if (owner && !preview.contains(event.target) && !owner.contains(event.target)) close();
  });
  document.addEventListener('click', event => {
    const link = citationAt(event.target);
    if (link && event.detail > 0 && pointer !== 'mouse' && owner !== link) { event.preventDefault(); open(link); return; }
    if (link || (preview.contains(event.target) && event.target.closest('a'))) close();
  });
  document.addEventListener('keydown', event => {
    if (event.key !== 'Escape' || !owner) return;
    const link = owner, inside = preview.contains(document.activeElement);
    close();
    if (inside) { quiet = link; link.focus(); quiet = null; }
  });
  document.addEventListener('scroll', () => { if (owner) requestAnimationFrame(place); }, { capture: true, passive: true });
  addEventListener('resize', close);
}
const search = document.querySelector('#course-search');
if (search) {
  const results = document.querySelector('#search-results');
  const status = document.querySelector('#search-status');
  let pages;
  async function update() {
    const query = search.value.trim().toLowerCase();
    results.replaceChildren();
    if (!query) { status.textContent = 'Search lecture notes, assignments, and course resources.'; return; }
    try {
      if (!pages) { const response = await fetch('search-index.json'); if (!response.ok) throw Error(); pages = await response.json(); }
      if (query !== search.value.trim().toLowerCase()) return;
      const terms = query.split(/\s+/);
      const matches = pages.filter(page => terms.every(term => (page.title + ' ' + page.text).toLowerCase().includes(term)));
      status.textContent = matches.length + (matches.length === 1 ? ' result' : ' results');
      for (const page of matches) {
        const article = document.createElement('article'); article.className = 'search-result';
        const heading = document.createElement('h2'); const link = document.createElement('a');
        link.href = page.url; link.textContent = page.title; heading.append(link);
        const snippet = document.createElement('p');
        const start = Math.max(0, page.text.toLowerCase().indexOf(terms[0]) - 60);
        snippet.textContent = (start ? '…' : '') + page.text.slice(start, start + 230) + '…';
        article.append(heading, snippet); results.append(article);
      }
    } catch { status.textContent = 'Search could not load. Please use the Lectures or Assignments links.'; }
  }
  search.addEventListener('input', update);
}
