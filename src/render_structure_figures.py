"""Render publication-style 3D structure figures from the AlphaFold models.

Outputs (results/figures/):
  hero_triptych.png          GFAP / S100B / UCHL-1 cartoons coloured by pLDDT
  domain_views.png           domain-annotated views (GFAP rod/head, S100B EF-hands,
                             UCHL-1 catalytic triad)
  superposition_s100b.png    thesis-era S100B AlphaFold model vs current AFDB model
  uchl1_surface_rsasa.png    UCHL-1 surface coloured by relative SASA

Requires PyMOL (pymol-open-source). Model source: AlphaFold DB v6
(P14136 GFAP, P04271 S100B, P09936 UCHL-1), fetched by fetch_structures.py.
"""
from pathlib import Path
import csv

from PIL import Image, ImageDraw, ImageFont
from pymol import cmd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FIG = ROOT / "results" / "figures"
TMP = FIG / "_renders"
TMP.mkdir(parents=True, exist_ok=True)

DARK = "0x171233"
VIOLET = "0x5e17eb"
TEAL = "0x0e7c86"
GREY = "0xc9c4dd"
ORANGE = "0xf97316"

PROTEINS = [
    ("GFAP", "P14136", 432),
    ("S100B", "P04271", 92),
    ("UCHL-1", "P09936", 223),
]


def mean_plddt(pdb: Path) -> float:
    vals = []
    for line in pdb.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            vals.append(float(line[60:66]))
    return sum(vals) / len(vals)


def base_scene(bg=DARK):
    cmd.reinitialize()
    cmd.bg_color(bg)
    cmd.set("ray_opaque_background", 1)
    cmd.set("antialias", 2)
    cmd.set("ray_trace_mode", 1)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("specular", 0.25)
    cmd.set("ambient", 0.45)
    cmd.set("direct", 0.55)
    cmd.set("orthoscopic", 1)


def plddt_color(obj: str):
    cmd.color("0xff7d45", f"{obj} and b < 50")
    cmd.color("0xffdb13", f"{obj} and b >= 50 and b < 70")
    cmd.color("0x65cbf3", f"{obj} and b >= 70 and b < 90")
    cmd.color("0x0053d6", f"{obj} and b >= 90")


def render(out: Path, w=1500, h=1250):
    cmd.ray(w, h)
    cmd.png(str(out), dpi=300)
    print("rendered", out.name)


def hero_panels():
    paths = []
    for name, acc, _n in PROTEINS:
        base_scene(DARK)
        cmd.load(str(DATA / f"{acc}.pdb"), name)
        cmd.hide("everything")
        cmd.show("cartoon", name)
        plddt_color(name)
        cmd.orient(name)
        if name == "GFAP":
            cmd.rotate("z", -38)
            cmd.rotate("y", 18)
        cmd.zoom(name, buffer=4)
        out = TMP / f"hero_{name}.png"
        render(out)
        paths.append(out)
    return paths


def domain_panels():
    paths = []
    # GFAP domains
    base_scene("white")
    cmd.load(str(DATA / "P14136.pdb"), "GFAP")
    cmd.hide("everything"); cmd.show("cartoon", "GFAP")
    cmd.color(GREY, "GFAP")
    cmd.color(TEAL, "GFAP and resi 6-67")
    cmd.color(VIOLET, "GFAP and resi 68-376")
    cmd.orient("GFAP"); cmd.rotate("z", -38); cmd.rotate("y", 18); cmd.zoom("GFAP", buffer=4)
    out = TMP / "domain_GFAP.png"; render(out); paths.append(out)

    # S100B EF-hand lobes
    base_scene("white")
    cmd.load(str(DATA / "P04271.pdb"), "S100B")
    cmd.hide("everything"); cmd.show("cartoon", "S100B")
    cmd.color(GREY, "S100B")
    cmd.color(TEAL, "S100B and resi 4-47")
    cmd.color(VIOLET, "S100B and resi 49-84")
    cmd.color(ORANGE, "S100B and resi 62-74")
    cmd.orient("S100B"); cmd.zoom("S100B", buffer=4)
    out = TMP / "domain_S100B.png"; render(out); paths.append(out)

    # UCHL-1 catalytic triad
    base_scene("white")
    cmd.load(str(DATA / "P09936.pdb"), "UCHL1")
    cmd.hide("everything"); cmd.show("cartoon", "UCHL1")
    cmd.color("0xb7a6f5", "UCHL1")
    for resi, col in [(90, ORANGE), (161, TEAL), (176, "0xd6336c")]:
        cmd.show("sticks", f"UCHL1 and resi {resi}")
        cmd.show("spheres", f"UCHL1 and resi {resi} and name CA")
        cmd.color(col, f"UCHL1 and resi {resi}")
    cmd.set("sphere_scale", 0.7)
    cmd.set("stick_radius", 0.26)
    cmd.set("label_size", 22)
    cmd.set("label_color", "black")
    cmd.orient("UCHL1"); cmd.rotate("y", 22); cmd.rotate("x", -8); cmd.zoom("UCHL1", buffer=12)
    out = TMP / "domain_UCHL1.png"; render(out); annotate_triad(out); paths.append(out)
    return paths


def superposition():
    base_scene("white")
    thesis = DATA / "drive" / "S100B" / "3. 3D - Structure" / "AlphaFold" / "S100B - ALPHAFOLD.pdb"
    cmd.load(str(DATA / "P04271.pdb"), "current")
    cmd.load(str(thesis), "thesis")
    cmd.hide("everything")
    cmd.show("cartoon", "current"); cmd.show("cartoon", "thesis")
    cmd.color(VIOLET, "current")
    cmd.color(TEAL, "thesis")
    cmd.set("cartoon_transparency", 0.35, "thesis")
    cmd.align("thesis", "current")
    cmd.orient("current"); cmd.zoom("current", buffer=4)
    out = FIG / "superposition_s100b.png"
    render(out, 1700, 1250)
    im = Image.open(out).convert("RGB")
    strip = Image.new("RGB", (im.width, 150), "white")
    d = ImageDraw.Draw(strip)
    d.rounded_rectangle([60, 52, 130, 98], radius=8, fill=(94, 23, 235))
    d.text((150, 75), "Current AlphaFold DB model (P04271)", font=font(38), fill=(23, 18, 51), anchor="lm")
    d.rounded_rectangle([60, 108, 130, 144], radius=8, fill=(14, 124, 134))
    d.text((150, 126), "Thesis-era AlphaFold model (translucent)", font=font(38), fill=(23, 18, 51), anchor="lm")
    d.text((im.width - 60, 92), "TM-score 0.9941 · RMSD 0.27 A", font=font(42, True), fill=(23, 18, 51), anchor="rm")
    canvas = Image.new("RGB", (im.width, im.height + 150), "white")
    canvas.paste(im, (0, 0)); canvas.paste(strip, (0, im.height))
    canvas.save(out)
    return out


def uchl1_surface():
    rsasa = {}
    with open(ROOT / "results" / "sasa_per_residue.csv") as fh:
        for row in csv.DictReader(fh):
            if row["protein"] == "UCHL1":
                rsasa[int(row["position"])] = float(row["rsasa"])
    base_scene("white")
    cmd.load(str(DATA / "P09936.pdb"), "UCHL1")
    for resi, val in rsasa.items():
        cmd.alter(f"UCHL1 and resi {resi}", f"b={val * 100:.1f}")
    cmd.hide("everything")
    cmd.show("surface", "UCHL1")
    cmd.spectrum("b", "0x3b1d8f 0x5e17eb 0x65cbf3 0xf2f0fa", "UCHL1", minimum=0, maximum=100)
    cmd.set("transparency", 0.08)
    for resi, col in [(90, ORANGE), (161, TEAL), (176, "0xd6336c")]:
        cmd.show("spheres", f"UCHL1 and resi {resi} and name CA")
        cmd.color(col, f"UCHL1 and resi {resi}")
    cmd.set("sphere_scale", 0.5)
    cmd.set("label_size", 22); cmd.set("label_color", "black")
    cmd.orient("UCHL1"); cmd.rotate("y", 22); cmd.rotate("x", -8); cmd.zoom("UCHL1", buffer=12)
    out = FIG / "uchl1_surface_rsasa.png"
    render(out, 1700, 1250)
    annotate_surface(out)
    return out


def font(size, bold=False):
    candidates = [
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    ]
    for c in candidates:
        if Path(c).exists():
            return ImageFont.truetype(c, size)
    return ImageFont.load_default()


def autocrop(im, bg, tol=18, pad=25):
    import numpy as np
    a = np.asarray(im).astype(int)
    mask = (abs(a - np.array(bg)).sum(axis=2) > tol)
    ys, xs = np.where(mask)
    if len(xs) == 0:
        return im
    return im.crop((max(xs.min() - pad, 0), max(ys.min() - pad, 0),
                    min(xs.max() + pad, im.width), min(ys.max() + pad, im.height)))


def _centroid(im, rgb, tol=90):
    import numpy as np
    a = np.asarray(im).astype(int)
    d = abs(a - np.array(rgb)).sum(axis=2)
    ys, xs = np.where(d < tol)
    if len(xs) == 0:
        return None
    return float(xs.mean()), float(ys.mean())


def annotate_triad(path: Path):
    im = Image.open(path).convert("RGB")
    d = ImageDraw.Draw(im)
    marks = [((249, 115, 22), "Cys90", (-210, 90)), ((14, 124, 134), "His161", (90, 120)), ((214, 51, 108), "Asp176", (110, -110))]
    for rgb, text, (dx, dy) in marks:
        c = _centroid(im, rgb)
        if c is None:
            continue
        x, y = c
        tx, ty = x + dx, y + dy
        d.line([x, y, tx, ty], fill=(23, 18, 51), width=4)
        d.ellipse([x - 7, y - 7, x + 7, y + 7], fill=(23, 18, 51))
        d.text((tx, ty), text, font=font(52, True), fill=(23, 18, 51), anchor="mm",
               stroke_width=6, stroke_fill="white")
    im.save(path)
    return path


def annotate_surface(path: Path):
    im = Image.open(path).convert("RGB")
    strip_h = 170
    canvas = Image.new("RGB", (im.width, im.height + strip_h), "white")
    canvas.paste(im, (0, 0))
    d = ImageDraw.Draw(canvas)
    x0, y0, x1, y1 = 90, im.height + 45, 760, im.height + 90
    for i in range(x1 - x0):
        f = i / (x1 - x0)
        # dark violet -> violet -> light blue -> pale
        stops = [(59, 29, 143), (94, 23, 235), (101, 203, 243), (242, 240, 250)]
        seg = min(int(f * 3), 2); sf = f * 3 - seg
        col = tuple(int(stops[seg][k] + sf * (stops[seg + 1][k] - stops[seg][k])) for k in range(3))
        d.line([x0 + i, y0, x0 + i, y1], fill=col)
    d.rectangle([x0, y0, x1, y1], outline=(23, 18, 51), width=3)
    d.text((x0, y1 + 38), "buried (rSASA < 0.25)", font=font(34), fill=(23, 18, 51), anchor="lm")
    d.text((x1, y1 + 38), "exposed", font=font(34), fill=(23, 18, 51), anchor="rm")
    d.text((im.width - 90, im.height + 70), "catalytic triad in the central cleft", font=font(36, True), fill=(23, 18, 51), anchor="rm")
    d.text((im.width - 90, im.height + 120), "Cys90 · His161 · Asp176", font=font(34), fill=(90, 85, 112), anchor="rm")
    canvas.save(path)
    return path


def compose_triptych(panels):
    W, H = 2700, 1180
    canvas = Image.new("RGB", (W, H), (23, 18, 51))
    draw = ImageDraw.Draw(canvas)
    labels = []
    for name, acc, n in PROTEINS:
        labels.append((name, f"{n} aa · mean pLDDT {mean_plddt(DATA / f'{acc}.pdb'):.1f} · {acc}"))
    pw = W // 3
    for i, p in enumerate(panels):
        im = autocrop(Image.open(p).convert("RGB"), (23, 18, 51))
        im.thumbnail((pw - 30, 920))
        x = i * pw + (pw - im.width) // 2
        canvas.paste(im, (x, 70))
        draw.text((i * pw + pw // 2, 990), labels[i][0], font=font(54, True), fill="white", anchor="mm")
        draw.text((i * pw + pw // 2, 1050), labels[i][1], font=font(34), fill=(207, 198, 245), anchor="mm")
    # pLDDT legend
    lx, ly = 60, 1115
    draw.text((lx, ly), "pLDDT:", font=font(30, True), fill="white", anchor="lm")
    lx += 130
    for col, txt in [((0, 83, 214), ">90"), ((101, 203, 243), "70-90"), ((255, 219, 19), "50-70"), ((255, 125, 69), "<50")]:
        draw.rounded_rectangle([lx, ly - 16, lx + 54, ly + 16], radius=6, fill=col)
        draw.text((lx + 66, ly), txt, font=font(30), fill="white", anchor="lm")
        lx += 240
    draw.text((W - 60, ly), "AlphaFold DB v6", font=font(30), fill=(164, 155, 201), anchor="rm")
    out = FIG / "hero_triptych.png"
    canvas.save(out)
    print("composed", out.name)
    return out


def compose_domains(panels):
    W, H = 2700, 1120
    canvas = Image.new("RGB", (W, H), "white")
    draw = ImageDraw.Draw(canvas)
    notes = [
        ("GFAP", "teal PF04732 head 6-67 · violet PF00038 rod 68-376"),
        ("S100B", "EF-hand lobes 4-47 / 49-84 · orange Ca-binding loop 62-74"),
        ("UCHL-1", "catalytic triad Cys90 · His161 · Asp176"),
    ]
    pw = W // 3
    for i, p in enumerate(panels):
        im = autocrop(Image.open(p).convert("RGB"), (255, 255, 255))
        im.thumbnail((pw - 30, 900))
        x = i * pw + (pw - im.width) // 2
        canvas.paste(im, (x, 30))
        draw.text((i * pw + pw // 2, 945), notes[i][0], font=font(52, True), fill=(23, 18, 51), anchor="mm")
        draw.text((i * pw + pw // 2, 1010), notes[i][1], font=font(29), fill=(90, 85, 112), anchor="mm")
    out = FIG / "domain_views.png"
    canvas.save(out)
    print("composed", out.name)
    return out


if __name__ == "__main__":
    compose_triptych(hero_panels())
    compose_domains(domain_panels())
    superposition()
    uchl1_surface()
