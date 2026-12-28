"""One self-contained HTML page about a finished run: ``python -m toporlogy report RUN``.

It is written from the files of the run folder only (``summary.json``, ``history.jsonl``, ``result.npz``,
``setup.json``, ``config.resolved.yaml`` and the JSON files of the post steps), so it can be made later and elsewhere.
No network, no plotting library: the design is an embedded picture (2-D) or an isometric drawing of the voxels (3-D),
the histories are inline SVG with a hover read-out and a table. The page also says what is verified about the physics
and the responses the run used, from the catalog (:mod:`toporlogy.configuration.catalog`).
"""
from __future__ import annotations

import base64
import html
import json
import math
import struct
import zlib
from pathlib import Path
from typing import Any

import numpy as np

__all__ = ["write_report"]

_CSS = """
:root{color-scheme:light;--bg:#f7f7f5;--card:#fff;--ink:#191919;--dim:#666;--line:#e4e4e0;--s1:#257de0;--s2:#f47230;
--s3:#00b894; --good:#008a17;--bad:#c8312f;--warn:#8a5a00;--seq:#257de0} @media(prefers-color-scheme:dark){:root{
color-scheme:dark;--bg:#111;--card:#191919;--ink:#efefef;--dim:#9c9c9c;--line:#2e2e2e; --s1:#338ced;--s2:#e76624;
--s3:#00a888;--good:#0aac23;--bad:#eb6263;--warn:#d28e05;--seq:#338ced}} *{box-sizing:border-box}body{margin:0;
background:var(--bg);color:var(--ink);font:15px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif} main{
max-width:1080px;margin:0 auto;padding:28px 20px 60px}h1{font-size:26px;line-height:1.2;margin:0 0 6px}h2{
font-size:17px;margin:0 0 10px} .dim{color:var(--dim)}.card{background:var(--card);border:1px solid var(--line);
border-radius:10px;padding:18px 20px;margin-top:16px} .grid{display:grid;
grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:16px}.grid>.card{margin-top:0} .tag{
display:inline-block;border:1px solid currentColor;border-radius:999px;padding:1px 10px;font-size:13px;
font-weight:600} .good{color:var(--good)}.bad{color:var(--bad)}.warn{color:var(--warn)} table{
border-collapse:collapse;width:100%;font-size:14px}th,td{text-align:left;padding:5px 10px 5px 0;
border-bottom:1px solid var(--line); vertical-align:top}td.n,th.n{text-align:right;
font-variant-numeric:tabular-nums}.scroll{overflow-x:auto} pre{overflow:auto;
font:12.5px/1.45 ui-monospace,Consolas,monospace;margin:0}code{font:13px ui-monospace,Consolas,monospace} .design{
position:relative;width:100%}.design .m{position:absolute;inset:0;background:var(--ink);mask-size:100% 100%;
-webkit-mask-size:100% 100%} .design svg{position:absolute;inset:0;width:100%;height:100%}.design .f{
border:1px solid var(--line);position:absolute;inset:0} svg text{fill:var(--dim);font:12px system-ui,sans-serif}
.plot{position:relative}.tip{position:absolute;pointer-events:none;background:var(--card);
border:1px solid var(--line);border-radius:6px;padding:4px 8px;font-size:12.5px;display:none;white-space:nowrap;
box-shadow:0 2px 8px #0002} summary{cursor:pointer}.key{display:inline-block;width:14px;height:3px;
border-radius:2px;margin:0 6px 3px 0}
"""

_JS = """
document.querySelectorAll('.plot').forEach(p=>{const d=JSON.parse(p.dataset.v),s=p.querySelector('svg'),
t=p.querySelector('.tip'), c=p.querySelector('.cross');s.addEventListener('pointermove',e=>{
const r=s.getBoundingClientRect(),x=(e.clientX-r.left)/r.width*d.w; let i=Math.round((x-d.x0)/(d.x1-d.x0)*(d.n-1));
i=Math.max(0,Math.min(d.n-1,i));const X=d.x0+(d.x1-d.x0)*(d.n>1?i/(d.n-1):0); c.setAttribute('x1',X);
c.setAttribute('x2',X);c.style.display='';t.style.display='block';
const g=v=>v==null?'–':Number(v).toPrecision(5);
t.innerHTML='iteration '+d.it[i]+d.s.map(q=>'<br>'+q[0]+': <b>'+g(q[1][i])+'</b>').join('');
t.style.left=Math.min(r.width-t.offsetWidth-4,X/d.w*r.width+10)+'px';t.style.top='8px'});
s.addEventListener('pointerleave',()=>{t.style.display='none';c.style.display='none'})});
"""


def _e(v: Any) -> str:
    return html.escape(str(v))


def _num(v: Any) -> str:
    if v is None:
        return "–"
    if isinstance(v, bool):
        return "yes" if v else "no"
    return f"{v:.5g}" if isinstance(v, int | float) else _e(v)


def _png(alpha: np.ndarray) -> str:
    """Base64 PNG (black with ``alpha``) of an (rows, columns) array in [0, 1]."""
    a = np.clip(np.rint(np.asarray(alpha, float) * 255), 0, 255).astype(np.uint8)
    raw = b"".join(b"\0" + np.stack([np.zeros_like(r), r], axis=1).tobytes() for r in a)

    def chunk(kind: bytes, data: bytes) -> bytes:
        return struct.pack(">I", len(data)) + kind + data + struct.pack(">I", zlib.crc32(kind + data))
    head = struct.pack(">IIBBBBB", a.shape[1], a.shape[0], 8, 4, 0, 0, 0)                 # grey with alpha, 8 bit
    out = b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", head) + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b"")
    return base64.b64encode(out).decode("ascii")


def _plane(x: np.ndarray, overlay: str = "") -> str:
    nx, ny = x.shape
    k = max(1, 900 // nx)
    img = np.kron(x.T[::-1], np.ones((k, k)))
    url = f"url(data:image/png;base64,{_png(img)})"
    return (f'<div class="design" style="aspect-ratio:{nx}/{ny}"><div class="f"></div><div class="m" role="img" '
            f'aria-label="density of the design" style="mask-image:{url};-webkit-mask-image:{url}"></div>'
            f'<svg viewBox="0 0 {nx} {ny}" preserveAspectRatio="none">{overlay}</svg></div>')


def _isometric(x: np.ndarray, level: float = 0.5, most: int = 24000) -> str:
    """SVG of the visible voxel faces (+x, −y, +z towards the viewer), far ones first."""
    s = x > level
    step = 1
    while True:
        faces = [(ax, np.argwhere(s & ~np.roll(np.pad(s, 1), -sg, axis=ax)[1:-1, 1:-1, 1:-1])) for ax, sg in
                 ((0, 1), (1, -1), (2, 1))]
        if sum(len(f) for _, f in faces) <= most or min(s.shape) < 4:
            break
        n = [d // 2 * 2 for d in s.shape]
        s = x[: n[0], : n[1], : n[2]].reshape(n[0] // 2, 2, n[1] // 2, 2, n[2] // 2, 2).mean(axis=(1, 3, 5)) > level
        x, step = s.astype(float), step * 2
    c30, s30 = math.cos(math.pi / 6), 0.5

    def flat(p: np.ndarray) -> np.ndarray:
        return np.stack([(p[..., 0] + p[..., 1]) * c30, (p[..., 0] - p[..., 1]) * s30 - p[..., 2]], axis=-1)
    quads = {0: [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)], 1: [(0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)],
             2: [(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]}
    items = []
    for ax, f in faces:
        if len(f):
            P = flat(f[:, None, :] + np.array(quads[ax], float)[None])
            depth = f[:, 0] - f[:, 1] + f[:, 2]
            items += [(int(d), ax, p) for d, p in zip(depth, P, strict=True)]
    if not items:
        return '<p class="dim">no solid voxel</p>'
    allp = np.concatenate([p for _, _, p in items])
    lo, hi = allp.min(axis=0), allp.max(axis=0)
    w, h = (hi - lo) + 1
    order = sorted(items, key=lambda t: t[0])
    body = "".join(f'<path class="q{ax}" d="M' + "L".join(f"{a:.2f} {b:.2f}" for a, b in p - lo + 0.5) + 'Z"/>'
                   for _, ax, p in order)
    return (f'<svg viewBox="0 0 {w:.2f} {h:.2f}" style="width:100%;max-height:520px" role="img" '
            'aria-label="voxels of the design"><style>.q0{fill:#7d8da1}.q1{fill:#5c6c80}.q2{fill:#b4c0cf}'
            '.q0,.q1,.q2{stroke:#0002;stroke-width:.03}'
            f'</style>{body}</svg>' + (f'<p class="dim">drawn on every {step}. voxel</p>' if step > 1 else ""))


_CORNERS = {"T3": 3, "T6": 3, "T7": 3, "Q4": 4, "Q9": 4, "T4": 4, "T10": 4, "T11": 4, "H8": 8}
_FACES = {"tet": ((0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2)),
          "hex": ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))}


def _mesh_picture(P: np.ndarray, cells: np.ndarray, element: str, x: np.ndarray, most: int = 60_000) -> str:
    """The design on the cells of a mesh: grey values in the plane; in space the surface of the cells above 0.5, seen
    from one corner, far faces first."""
    C = cells[:, :_CORNERS[element]]

    def shapes(Q: np.ndarray) -> str:
        return "".join("M" + "L".join(f"{a:.4g} {b:.4g}" for a, b in q) + "Z" for q in Q)
    if P.shape[1] == 2:
        if len(C) > most:
            return f'<p class="dim">{len(C)} cells are too many for a drawing here; see the .vtu file</p>'
        lo, hi = P[np.unique(C)].min(axis=0), P[np.unique(C)].max(axis=0)
        f = 1000.0 / float((hi - lo).max())
        Q = np.stack([(P[..., 0] - lo[0]) * f, (hi[1] - P[..., 1]) * f], axis=-1)[C]
        level = np.rint(np.clip(x, 0.0, 1.0) * 16).astype(int)
        body = "".join(f'<path d="{shapes(Q[level == k])}" fill-opacity="{k / 16:g}" stroke-opacity="{k / 16:g}"/>'
                       for k in range(1, 17) if (level == k).any())
        edge = np.sort(np.concatenate([C[:, [i, (i + 1) % C.shape[1]]] for i in range(C.shape[1])]), axis=1)
        uniq, count = np.unique(edge, axis=0, return_counts=True)
        E = np.stack([(P[..., 0] - lo[0]) * f, (hi[1] - P[..., 1]) * f], axis=-1)[uniq[count == 1]]
        rim = "".join(f"M{a[0]:.4g} {a[1]:.4g}L{b[0]:.4g} {b[1]:.4g}" for a, b in E)
        w, h = (hi - lo) * f
        return (f'<svg viewBox="-3 -3 {w + 6:.1f} {h + 6:.1f}" style="width:100%;max-height:560px" role="img" '
                'aria-label="density of the design"><g fill="currentColor" stroke="currentColor" stroke-width=".6">'
                f'{body}</g><path d="{rim}" fill="none" stroke="currentColor" stroke-opacity=".45" '
                'stroke-width="1.5"/></svg>')
    solid = C[x > 0.5]
    if not len(solid):
        return '<p class="dim">no solid cell</p>'
    faces = np.concatenate([solid[:, f] for f in _FACES["hex" if solid.shape[1] == 8 else "tet"]])
    _, first, count = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    faces = faces[first[count == 1]]
    if len(faces) > most:
        return f'<p class="dim">{len(faces)} faces are too many for a drawing here; see the .vtu file</p>'
    c30 = math.cos(math.pi / 6)
    look = np.array([1.0, -1.0, 1.0]) / math.sqrt(3.0)
    flat = np.column_stack([(P[:, 0] + P[:, 1]) * c30, (P[:, 0] - P[:, 1]) * 0.5 - P[:, 2]])
    V = P[faces]
    n = np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0])
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    out = np.einsum("ij,ij->i", n, V.mean(axis=1) - P[solid].mean(axis=(0, 1)))
    n = n * np.where(out < 0, -1.0, 1.0)[:, None] if solid.shape[1] == 4 else n
    order = np.argsort(V.mean(axis=1) @ look)
    used = np.unique(faces)
    lo, hi = flat[used].min(axis=0), flat[used].max(axis=0)
    f = 1000.0 / float((hi - lo).max())
    Q = (flat - lo) * f
    shade = np.clip(0.45 + 0.5 * np.abs(n @ np.array([0.25, -0.5, 0.83])), 0.0, 1.0)
    grey = np.rint(np.array([[150, 166, 186]]) * shade[:, None]).astype(int)
    body = "".join(f'<path d="{shapes(Q[faces[i]][None])}" fill="#{r:02x}{g:02x}{b:02x}"/>'
                   for i, (r, g, b) in zip(order.tolist(), grey[order].tolist(), strict=True))
    w, h = (hi - lo) * f
    return (f'<svg viewBox="-3 -3 {w + 6:.1f} {h + 6:.1f}" style="width:100%;max-height:560px" role="img" '
            f'aria-label="solid cells of the design"><g stroke="#0002" stroke-width=".6">{body}</g></svg>')


def _mesh_design(cfg: dict[str, Any], x: np.ndarray) -> str:
    """The design of a study on a mesh; the mesh is made again from the config (the meshers give the same mesh)."""
    from toporlogy.configuration.mesh_build import _mesh, is_mesh_config
    if not is_mesh_config(cfg) or cfg["domain"].get("type") != "mesh":
        return ""
    try:
        m = _mesh(cfg["domain"])
    except Exception as e:  # noqa: BLE001 - a page without the picture is better than none
        return f'<p class="dim">the mesh could not be made again for a drawing: {_e(e)}</p>'
    return _mesh_picture(m.points, m.cells, m.element, x) if len(x) == m.n_cells else ""


def _ticks(lo: float, hi: float, n: int = 4) -> list[float]:
    span = hi - lo
    raw = span / n
    mag = 10.0 ** math.floor(math.log10(raw))
    step = next(m * mag for m in (1, 2, 2.5, 5, 10) if m * mag >= raw)
    a = math.ceil(lo / step - 1e-9) * step
    return [a + i * step for i in range(int((hi - a) / step + 1e-9) + 1)]


def _chart(title: str, its: list[int], series: list[tuple[str, list[float | None]]], limit: float | None = None,
           limit_name: str = "") -> str:
    """Line chart on one axis; logarithmic when the values span more than two decades."""
    w, h, x0, x1, y0, y1 = 520, 250, 58, 500, 18, 214
    vals = [v for _, s in series for v in s if v is not None and math.isfinite(v)]
    vals += [limit] if limit is not None else []
    if len(its) < 2 or not vals:
        return ""
    lo, hi = min(vals), max(vals)
    log = lo > 0 and hi / lo > 100
    f = (lambda v: math.log10(v)) if log else (lambda v: v)
    a, b = f(lo), f(hi)
    pad = 0.05 * (b - a) if b > a else max(abs(b), 1.0) * 0.05
    a, b = a - pad, b + pad

    def X(i: float) -> float:
        return x0 + (x1 - x0) * i / (len(its) - 1)

    def Y(v: float) -> float:
        return y1 - (y1 - y0) * (f(v) - a) / (b - a)
    marks = [10.0 ** k for k in range(math.ceil(a), math.floor(b) + 1)] if log else _ticks(a, b)
    out = [f'<line x1="{x0}" x2="{x1}" y1="{Y(m):.1f}" y2="{Y(m):.1f}" stroke="var(--line)"/><text x="{x0 - 8}" '
           f'y="{Y(m) + 4:.1f}" text-anchor="end">{m:.4g}</text>' for m in marks]
    for i in sorted({0, (len(its) - 1) // 2, len(its) - 1}):
        out.append(f'<text x="{X(i):.1f}" y="{y1 + 20}" text-anchor="middle">{its[i]}</text>')
    if limit is not None:
        out.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(limit):.1f}" y2="{Y(limit):.1f}" stroke="var(--dim)" '
                   f'stroke-width="1.5" stroke-dasharray="6 4"/><text x="{x1}" y="{Y(limit) - 6:.1f}" '
                   f'text-anchor="end">{_e(limit_name)}</text>')
    for k, (_, s) in enumerate(series):
        d, up = [], True
        for i, v in enumerate(s):
            if v is None or not math.isfinite(v) or (log and v <= 0):
                up = True
                continue
            d.append(f"{'M' if up else 'L'}{X(i):.1f} {Y(v):.1f}")
            up = False
        out.append(f'<path d="{"".join(d)}" fill="none" stroke="var(--s{k + 1})" stroke-width="2" '
                   'stroke-linejoin="round"/>')
    clean = [[_e(n), [None if v is None or not math.isfinite(v) else v for v in s]] for n, s in series]
    data = html.escape(json.dumps({"w": w, "x0": x0, "x1": x1, "n": len(its), "it": its, "s": clean}))
    named = " &nbsp; ".join(f'<span class="key" style="background:var(--s{k + 1})"></span>{_e(n)}'
                            for k, (n, _) in enumerate(series))
    keys = f'<p class="dim" style="margin:4px 0 0">{named}</p>' if len(series) > 1 else ""
    unit = "iteration, logarithmic scale" if log else "iteration"
    return (f'<div class="card"><h2>{_e(title)}</h2><div class="plot" data-v="{data}">'
            f'<svg viewBox="0 0 {w} {h}" style="width:100%" role="img" aria-label="{_e(title)} over the iterations">'
            f'{"".join(out)}<line class="cross" style="display:none" y1="{y0}" y2="{y1}" stroke="var(--dim)"/>'
            f'<text x="{(x0 + x1) / 2}" y="{h - 2}" text-anchor="middle">{unit}</text></svg><div class="tip"></div>'
            f'</div>{keys}</div>')


def _json(p: Path) -> dict[str, Any]:
    return dict(json.loads(p.read_text(encoding="utf-8"))) if p.is_file() else {}


def _overlay(folder: Path, cfg: dict[str, Any], shape: tuple[int, ...]) -> tuple[str, str]:
    """(SVG, caption) drawn over a plane design: patches of the damage check, bars of the Michell reference."""
    ny, svg, text = shape[1], "", []
    dmg = _json(folder / "damage_check.json")
    if dmg:
        top = max(r["ratio"] for r in dmg["cases"])
        w, h = dmg["size"]
        for r in dmg["cases"]:
            t = math.log(max(r["ratio"], 1.0)) / math.log(max(top, 1.0 + 1e-9))
            i, j = r["corner"]
            svg += (f'<rect x="{i}" y="{ny - j - h}" width="{w}" height="{h}" fill="var(--seq)" '
                    f'fill-opacity="{0.75 * t:.3f}"><title>loss of this patch: compliance × {r["ratio"]:.3g}</title>'
                    '</rect>')
        text.append(f"blue: patches whose loss hurts most (darkest: compliance × {top:.3g})")
    mic = _json(folder / "michell_reference.json")
    if mic:
        dom = cfg.get("domain") or {}
        h0 = float(dom.get("h") or 1.0) if not isinstance(dom.get("h"), str) else 1.0
        big = max(b["area"] for b in mic["truss"])
        svg += "".join(
            f'<line x1="{b["from"][0] / h0:.3f}" y1="{ny - b["from"][1] / h0:.3f}" x2="{b["to"][0] / h0:.3f}" '
            f'y2="{ny - b["to"][1] / h0:.3f}" stroke="var(--s2)" stroke-width="{0.08 + 0.5 * b["area"] / big:.3f}"/>'
            for b in mic["truss"])
        text.append("orange: best truss for the same load and supports")
    return svg, "; ".join(text)


def _table(rows: list[list[Any]], head: list[str], numeric: tuple[int, ...] = ()) -> str:
    def cell(v: Any, i: int, tag: str) -> str:
        return f'<{tag}{" class=n" if i in numeric else ""}>{v if isinstance(v, str) else _num(v)}</{tag}>'
    body = "".join("<tr>" + "".join(cell(v, i, "td") for i, v in enumerate(r)) + "</tr>" for r in rows)
    return ('<div class="scroll"><table><thead><tr>' + "".join(cell(_e(v), i, "th") for i, v in enumerate(head))
            + f"</tr></thead><tbody>{body}</tbody></table></div>")


def _verification(cfg: dict[str, Any]) -> str:
    """Catalog status of the physics with every response of the run, with the tests that stand behind it."""
    from toporlogy.configuration.catalog import PHYSICS_INDEPENDENT, RESPONSE_MATRIX
    phys = str((cfg.get("physics") or {}).get("type", "elasticity"))
    names: list[str] = []

    def collect(s: Any) -> None:
        t = s.get("type") if isinstance(s, dict) else s
        if isinstance(s, dict):
            for k in ("response", "responses"):
                for v in (s[k] if isinstance(s.get(k), list) else [s.get(k)]):
                    if v is not None:
                        collect(v)
        if isinstance(t, str) and t not in names:
            names.append(t)
    collect(cfg.get("objective"))
    for c in cfg.get("constraints") or []:
        collect(c.get("response") if isinstance(c, dict) else c)
    rows = []
    for n in names:
        cell = RESPONSE_MATRIX.get(n, {}).get(phys)
        if cell is not None:
            status, tests, note = cell.status, cell.evidence, cell.reason or getattr(cell, "note", "")
        elif n in PHYSICS_INDEPENDENT:
            status, tests, note = "SUPPORTED", PHYSICS_INDEPENDENT[n], "does not depend on the physics"
        else:
            continue
        cls = {"SUPPORTED": "good", "NOT_VERIFIED": "bad", "NOT VERIFIED": "bad"}.get(status, "warn")
        ev = "<br>".join(f"<code>{_e(t.split('/')[-1])}</code>" for t in tests) or "–"
        rows.append([f"{_e(phys)} × {_e(n)}", f'<span class="{cls}">{_e(status)}</span>', ev, _e(note)])
    return _table(rows, ["combination", "status", "tests behind it", "note"]) if rows else ""


def _schedule_steps(hist: list[dict[str, Any]], its: list[int]) -> str:
    """When the schedule changed the problem: the curves jump there, and that is not the optimiser's doing."""
    out = []
    for key, name in (("beta", "projection sharpness β"), ("penal", "exponent p"), ("q", "exponent q")):
        v = [r.get(key) for r in hist]
        steps = [f"{_num(v[i])} (iteration {its[i]})" for i in range(1, len(v)) if v[i] != v[i - 1]]
        if v[0] is not None and steps:
            out.append(f"{name} {_num(v[0])}, then {', '.join(steps)}")
    return (f'<p class="dim">The schedule changed the problem during the run, so the curves can jump: '
            f'{_e("; ".join(out))}.</p>') if out else ""


def _granted(responses: list[dict[str, Any]]) -> str:
    """What the numbers of a run take for granted, and the responses whose derivative is missing somewhere."""
    from toporlogy.configuration.assumptions import ASSUMPTIONS, assumption_text
    names = list(dict.fromkeys(n for q in responses for n in q.get("assumes") or []))
    lines = [f"{_e(assumption_text(n))} <span class=\"dim\">"
             f"{_e(ASSUMPTIONS[n].otherwise) if n in ASSUMPTIONS else ''}</span>" for n in names]
    lines += [f"{_e(q['name'])} has {'no derivative' if q.get('derivative') == 'none' else 'two derivatives'} "
              f"{_e(q.get('where'))}" for q in responses if q.get("derivative") in ("kinks", "none")]
    return ("<details><summary>What these numbers take for granted</summary><ul>"
            + "".join(f"<li>{v}</li>" for v in lines) + "</ul></details>") if lines else ""


def write_report(folder: str | Path, out: str | Path | None = None) -> Path:
    """Write ``report.html`` (or ``out``) for the run in ``folder``; returns its path."""
    import yaml
    d = Path(folder)
    s = _json(d / "summary.json")
    if not s:
        raise FileNotFoundError(f"{d}: no summary.json (is this the folder of a finished run?)")
    setup = _json(d / "setup.json")

    def text(name: str) -> str:
        return (d / name).read_text(encoding="utf-8") if (d / name).is_file() else ""
    cfg_text = text("config.resolved.yaml")
    cfg = yaml.safe_load(cfg_text) or {}
    hist = [json.loads(v) for v in text("history.jsonl").splitlines() if v.strip()]
    ok = s.get("verdict") == "PASS"
    facts = [_e(s.get("status")), f'{_num(s.get("iterations"))} iterations', f'{_num(s.get("seconds"))} s',
             _e(s.get("created", "")), f'toporlogy at {_e(str(setup.get("git", "unknown"))[:12])}']
    parts = [f'<h1>{_e(s.get("name") or d.name)}</h1><p><span class="tag {"good" if ok else "bad"}">'
             f'{"✓" if ok else "✕"} {_e(s.get("verdict"))}</span> &nbsp; '
             f'<span class="dim">{" · ".join(facts)}</span></p>']
    if s.get("status") == "not converged":
        parts.append('<p class="warn">The run stopped at its iteration limit: the design still changed by more than '
                     'the tolerance. Check whether the objective below has levelled off.</p>')
    # ---- design
    if (d / "result.npz").is_file():
        with np.load(d / "result.npz") as z:
            x = np.asarray(z["xphys"], float) if "xphys" in z.files else None
        if x is not None and x.ndim == 2:
            svg, note = _overlay(d, cfg, x.shape)
            parts.append(f'<div class="card"><h2>Design</h2>{_plane(x, svg)}<p class="dim">{x.shape[0]} × {x.shape[1]} '
                         f'elements, dark = solid{"; " + note if note else ""}</p></div>')
        elif x is not None and x.ndim == 3:
            size = " × ".join(map(str, x.shape))
            parts.append(f'<div class="card"><h2>Design</h2>{_isometric(x)}<p class="dim">{size} elements, voxels '
                         'above density 0.5</p></div>')
        elif x is not None and x.ndim == 1:
            drawing = _mesh_design(cfg, x)
            if drawing:
                parts.append(f'<div class="card"><h2>Design</h2>{drawing}<p class="dim">{len(x)} cells, dark = solid'
                             '</p></div>')
    # ---- numbers
    says = {(q.get("role"), q.get("name")): q for q in s.get("responses") or []}

    def unit(role: str, name: Any) -> str:
        q = says.get((role, name), {})
        return _e(q.get("unit") or {"1": "", "": ""}.get(q.get("quantity", ""), q.get("quantity", "")))
    rows = [[f"{_e(s.get('objective_name'))} (objective)", s.get("objective"), "–",
             unit("objective", s.get("objective_name")), "–"]]
    for c in s.get("constraints") or []:
        good = c.get("verdict") == "PASS"
        rows.append([_e(c.get("name")), c.get("value"), c.get("upper"), unit("constraint", c.get("name")),
                     f'<span class="{"good" if good else "bad"}">{"✓" if good else "✕"} {_e(c.get("verdict"))}</span>'])
    parts.append('<div class="card"><h2>Result</h2>'
                 + _table(rows, ["quantity", "value", "limit", "unit", "verdict"], (1, 2))
                 + f'<p class="dim">optimality residual {_num(s.get("stationarity"))} · share of grey elements '
                   f'{_num(s.get("grey_fraction"))}{" · model " + _e(s["model"]) if s.get("model") else ""}</p>'
                 + _granted(s.get("responses") or []) + "</div>")
    # ---- histories
    if len(hist) > 1:
        its = [int(r.get("it", i + 1)) for i, r in enumerate(hist)]
        first = _chart(str(s.get("objective_name", "objective")), its, [("objective", [r.get("f0") for r in hist])])
        cons = [(str(c["name"]), [None if r.get(c["name"]) is None else r[c["name"]] / c["upper"] for r in hist])
                for c in (s.get("constraints") or []) if c.get("upper") and c["name"] in hist[0]][:3]
        what = cons[0][0] if len(cons) == 1 else "Constraints"
        second = _chart(f"{what}, value over limit", its, cons, 1.0, "limit") if cons else ""
        parts.append(f'<div class="grid" style="margin-top:16px">{first}{second}</div>{_schedule_steps(hist, its)}')
        keep = [r for i, r in enumerate(hist) if i % max(1, len(hist) // 40) == 0 or i == len(hist) - 1]
        cols = [k for k in hist[0] if k != "f0"]
        parts.append('<details class="card"><summary>History as a table</summary>' + _table(
            [[r.get(k) for k in cols] for r in keep], cols, tuple(range(len(cols)))) + "</details>")
    # ---- post steps
    for name, p in (s.get("post") or {}).items():
        if not isinstance(p, dict):
            continue
        state = p.get("passed")
        word = "✓ passed" if state else "✕ failed"
        tag = "" if state is None else f' <span class="tag {"good" if state else "bad"}">{word}</span>'
        items = [[_e(k), _num(v) if not isinstance(v, str) else _e(v)] for k, v in p.items()
                 if k not in ("summary", "passed") and isinstance(v, int | float | str | bool)]
        numbers = _table(items, ["quantity", "value"], (1,))
        more = f"<details><summary>Numbers</summary>{numbers}</details>" if items else ""
        parts.append(f'<div class="card"><h2>{_e(name)}{tag}</h2><p>{_e(p.get("summary") or p.get("error") or "")}</p>'
                     f'{more}</div>')
    # ---- verification, config, environment
    ver = _verification(cfg)
    if ver:
        parts.append(f'<div class="card"><h2>What is verified about this combination</h2>{ver}<p class="dim">From the '
                     "catalog of the installed version. The tests cover the method, not this design.</p></div>")
    env = [[_e(k), _e(setup[k])] for k in ("python", "numpy", "torch", "machine", "git") if k in setup]
    parts.append(f'<details class="card"><summary>Configuration</summary><pre>{_e(cfg_text)}</pre></details>'
                 f'<details class="card"><summary>Environment</summary>{_table(env, ["", ""])}</details>')
    page = ('<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" '
            f'content="width=device-width,initial-scale=1"><title>{_e(s.get("name") or d.name)}</title>'
            f'<style>{_CSS}</style></head><body><main>'
            f'{"".join(parts)}</main><script>{_JS}</script></body></html>\n')
    target = d / "report.html" if out is None else Path(out)
    target.write_text(page, encoding="utf-8", newline="\n")
    return target
