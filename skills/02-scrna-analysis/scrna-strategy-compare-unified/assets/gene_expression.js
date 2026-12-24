// The expression block and coordinates use the same frozen cell order.
function createGeneExplorer(index) {
  const choices = [];
  for (const chunk of index.chunks) {
    for (let row = 0; row < chunk.offsets.length - 1; row++) {
      const symbol = index.genes[choices.length];
      choices.push({title:symbol, signal:symbol, label:symbol, searchText:symbol.toLowerCase(), chunk, row});
    }
  }
  const alphabetical = choices.slice().sort((a, b) => a.title.localeCompare(b.title));
  const search = {
    clearOnEmpty:true, missingText:'未找到该基因',
    match(needle, typed) {
      const limit = 30;
      if (!needle) return alphabetical.slice(0, limit);
      const exact = [], prefix = [], other = [];
      for (const item of alphabetical) {
        if (item.title === typed) exact.unshift(item);
        else if (item.searchText === needle) exact.push(item);
        else if (prefix.length < limit && item.searchText.startsWith(needle)) prefix.push(item);
        else if (other.length < limit && item.searchText.includes(needle)) other.push(item);
      }
      return exact.concat(prefix, other).slice(0, limit);
    }
  };

  const cached = new Map();
  const pending = new Map();
  function load(url) {
    if (cached.has(url)) {
      const asset = cached.get(url);
      cached.delete(url);
      cached.set(url, asset);
      return Promise.resolve(asset);
    }
    if (pending.has(url)) return pending.get(url);
    const promise = new Promise((resolve, reject) => {
      const script = document.createElement('script');
      script.onload = () => {
        try {
          if (typeof script.geneBytes !== 'string') throw Error('无数据');
          const raw = atob(script.geneBytes);
          const bytes = new Uint8Array(raw.length);
          for (let i = 0; i < raw.length; i++) bytes[i] = raw.charCodeAt(i);
          const asset = {data:new DataView(bytes.buffer)};
          cached.set(url, asset);
          if (cached.size > 8) cached.delete(cached.keys().next().value);
          resolve(asset);
        } catch (error) {
          reject(Error('数据块无法解码 · '+url));
        } finally {
          script.remove();
        }
      };
      script.onerror = () => { script.remove(); reject(Error('无法加载本地数据块 · '+url)); };
      script.src = url;
      document.head.appendChild(script);
    }).finally(() => pending.delete(url));
    pending.set(url, promise);
    return promise;
  }

  const n = index.n_cells;
  function positions(asset) {
    if (asset.xy) return asset.xy;
    if (asset.data.byteLength !== 16*n) throw Error('坐标长度与细胞数不符');
    const xs = new Float64Array(n), ys = new Float64Array(n);
    let xmin = Infinity, xmax = -Infinity, ymin = Infinity, ymax = -Infinity;
    for (let i = 0; i < n; i++) {
      xs[i] = asset.data.getFloat64(i*8, true);
      ys[i] = asset.data.getFloat64((n+i)*8, true);
      xmin = Math.min(xmin, xs[i]); xmax = Math.max(xmax, xs[i]);
      ymin = Math.min(ymin, ys[i]); ymax = Math.max(ymax, ys[i]);
    }
    const width = Math.max(xmax-xmin, ymax-ymin)*1.05;
    if (!Number.isFinite(width) || width <= 0) throw Error('无有效的二维坐标范围');
    for (let i = 0; i < n; i++) {
      xs[i] = .5 + (xs[i]-(xmin+xmax)/2)/width;
      ys[i] = .5 - (ys[i]-(ymin+ymax)/2)/width;
    }
    asset.xy = {xs, ys};
    return asset.xy;
  }

  function expression(asset, choice) {
    const offsets = choice.chunk.offsets, total = offsets[offsets.length-1];
    if (asset.data.byteLength !== total*8) throw Error('表达数据长度不符');
    const start = offsets[choice.row], count = offsets[choice.row+1]-start;
    const cells = new Uint32Array(count), values = new Float32Array(count), order = new Uint32Array(count);
    for (let i=0; i<count; i++) {
      cells[i] = asset.data.getUint32((start+i)*4, true);
      values[i] = asset.data.getFloat32((total+start+i)*4, true);
      if (cells[i] >= n || (i && cells[i]<=cells[i-1]) || !Number.isFinite(values[i]) || values[i]<=0)
        throw Error('基因表达值或细胞索引无效');
      order[i] = i;
    }
    order.sort((a,b) => values[a] - values[b]);
    const zeros = n-count;
    const at = rank => rank < zeros ? 0 : values[order[rank-zeros]];
    const quantile = q => {
      const rank = (n-1)*q, lo = Math.floor(rank);
      return at(lo) + (rank-lo)*(at(Math.ceil(rank))-at(lo));
    };
    let limits;
    if (Object.hasOwn(index.limits, choice.signal)) limits = index.limits[choice.signal];
    else {
      limits = index.quantiles.map(quantile);
      if (limits[0] === limits[1]) limits = [at(0),at(n-1)];
    }
    return {order, cells, values, limits};
  }

  async function getPlot(choice, url) {
    const [points, block] = await Promise.all([load(url), load(choice.chunk.url)]);
    return {xy:positions(points), row:expression(block, choice), n, unit:index.unit};
  }
  return {choices, search, getPlot, load, positions};
}

function drawGenePlot(canvas, gene, embedding, plot) {
  const ctx = canvas.getContext('2d');
  if (!ctx) throw Error('浏览器无法绘制 Canvas');
  const {xy, row, n, unit} = plot;
  const [lo,hi] = row.limits;
  const size = canvas.width, side = size-64;
  // Viridis sampled over the same 0.04–0.96 interval as the preset signal panels.
  const stops = [[71,16,99],[70,50,126],[60,80,139],[47,107,142],[37,131,142],
                 [30,157,137],[49,181,123],[96,202,96],[160,218,57],[229,228,25]];
  const colors = Array.from({length:256}, (_, i) => {
    const t = i/255*(stops.length-1), k = Math.min(stops.length-2, Math.floor(t));
    return 'rgb('+stops[k].map((v,j) => Math.round(v+(t-k)*(stops[k+1][j]-v))).join(',')+')';
  });
  const bin = value => hi === lo ? 128 : Math.round(Math.max(0, Math.min(1, (value-lo)/(hi-lo)))*255);
  ctx.fillStyle = 'white';
  ctx.fillRect(0,0,size,canvas.height);
  ctx.textAlign = 'center';
  ctx.fillStyle = '#203540';
  ctx.font = '600 38px system-ui, sans-serif';
  ctx.fillText(gene, size/2, 48, size-42);
  function dot(i) { ctx.fillRect(Math.round(30+xy.xs[i]*side), Math.round(66+xy.ys[i]*side), 4, 4); }
  ctx.fillStyle = colors[bin(0)];
  for (let i=0; i<n; i++) dot(i);
  let last = -1;
  for (const j of row.order) {
    const color = bin(row.values[j]);
    if (color !== last) { ctx.fillStyle = colors[color]; last = color; }
    dot(row.cells[j]);
  }
  const left = Math.round(size*.28), barY = 80+side, barWidth = size-2*left;
  for (let i=0; i<256; i++) {
    ctx.fillStyle = colors[hi === lo ? 128 : i];
    ctx.fillRect(left+Math.floor(i*barWidth/256), barY, Math.ceil(barWidth/256)+1, 17);
  }
  const format = x => String(Number(x.toPrecision(4)));
  ctx.fillStyle = '#203540';
  ctx.font = '28px system-ui, sans-serif';
  ctx.textAlign = 'right'; ctx.fillText(format(lo), left-12, barY+17, left-24);
  ctx.textAlign = 'left'; ctx.fillText(format(hi), size-left+12, barY+17, left-24);
  ctx.textAlign = 'center'; ctx.fillText(unit, size/2, barY+57, size-40);
  const detection = row.cells.length ? '检出 '+row.cells.length.toLocaleString()+' / '+n.toLocaleString()+' 个细胞'
    : '当前细胞集未检出（0 / '+n.toLocaleString()+'）';
  return gene+' · '+embedding+' · '+unit+' · '+detection+' · 色阶 '+format(lo)+'–'+format(hi);
}
