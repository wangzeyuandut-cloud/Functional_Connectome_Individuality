"""Render the alternate main figures using copies of the original plot inputs."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import shutil
import subprocess
import tempfile

from PIL import Image, ImageDraw
from pypdf import PdfReader, PdfWriter


HERE = Path(__file__).resolve().parent
SOURCES = (
    ("Overview_rest_task", "Overview_cohort_columns.pdf"),
    ("Figure1_refined", "Figure1.pdf"),
    ("Figure2_watercolor", "Figure2_watercolor_q-u_labels.pdf"),
    ("Figure3_refined", "Figure3_R.pdf"),
    ("Figure4_refined", "Figure4_R.pdf"),
    ("Figure6_refined", "Figure6_refined.pdf"),
)


def crop(image, box, erase=()):
    def pixel_box(bounds):
        return tuple(round(value * size) for value, size in
                     zip(bounds, [image.width, image.height] * 2))
    if erase:
        image = image.copy()
        for rect in erase:
            ImageDraw.Draw(image).rectangle(pixel_box(rect), fill="white")
    return image.crop(pixel_box(box))


def stage_schematics(stage, figures, number):
    if number not in (3, 4):
        return
    with Image.open(figures / f"figures.{number:03d}.jpeg") as source:
        if number == 3:
            for col in range(5):
                left = col / 5
                crop(source, (left+.037, .232, left+.182, .383)).save(
                    stage / f"topology{col+1}.png")
        if number == 4:
            crop(source, (.030,.036,.632,.247), [(.58,.154,.65,.247)]).save(
                stage / "decomposition.png")
            crop(source, (.586,.031,.975,.248),
                 [(.580,.030,.661,.157), (.636,.030,.675,.047)]).save(
                stage / "split_scan.png")


def checked_run(command, cwd, env=None):
    proc = subprocess.run(command, cwd=cwd, env=env, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError(f"{command[0]} failed in {cwd}\n{proc.stdout}")
    return proc.stdout


def render(number, root, output):
    source, original_pdf = SOURCES[number - 1]
    scripts = HERE / "scripts"
    with tempfile.TemporaryDirectory(prefix=f"nmf-fig{number}-") as directory:
        stage = Path(directory)
        # Several existing scripts write diagnostics. Only their temporary copies are writable.
        shutil.copytree(root / source / "data", stage / "data")
        if number == 3:
            shutil.copy2(scripts / "harmonic_watercolor.R", stage)
        if number == 5:
            project = root.parent
            projection = project / "Data4Pub" / "outputs"
            fc = projection / "schaefer100_projection" / "V_matrix_all_4950x492.csv"
            with fc.open(newline="") as source, (stage / "example_fc.csv").open("w") as target:
                rows = csv.reader(source)
                next(rows)
                target.write("weight\n")
                for row in rows:
                    target.write(f"{row[1]}\n")
            shutil.copy2(project / "nmf_list_schaefer100_all8.rda", stage)
            shutil.copy2(projection / "schaefer100_projection_five_basis" /
                         "five_basis_results.rds", stage)
        stage_schematics(stage, root.parent / "manuscript" / "figures", number)
        env = {**os.environ, "NMF_STAGE": str(stage), "NMF_STYLE": str(scripts / "style.R")}
        env.pop("FIG6_OUTPUT_PDF", None)
        log = checked_run(["Rscript", "--vanilla", str(scripts / f"Figure{number:02d}.R")],
                          cwd=stage, env=env)
        if "Removed" in log or "Warning" in log:
            print(f"Figure {number} rendering messages\n{log}")
        page, = PdfReader(stage / original_pdf).pages
        page.scale_by((180 * 72 / 25.4) / float(page.mediabox.width))
        if number == 6:
            trim = float(page.mediabox.height) * .065
            for box in (page.cropbox, page.mediabox):
                box.lower_left = (0, trim)
        pdf = output / f"Figure{number:02d}_nature.pdf"
        writer = PdfWriter()
        writer.add_page(page)
        with pdf.open("wb") as stream:
            writer.write(stream)
        raster = stage / "export"
        checked_run(["pdftoppm", "-r", "320", "-singlefile", "-png", str(pdf), str(raster)],
                    cwd=stage)
        with Image.open(raster.with_suffix(".png")) as image:
            image.convert("RGB").save(output / f"Figure{number:02d}_nature.jpeg",
                                      quality=87, optimize=True, dpi=(320, 320))
        print(f"Figure {number} rendered")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figures", type=int, nargs="*",
                        metavar="FIGURE")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--source", required=True, help="Authorized figures input directory")
    parser.add_argument("--output", required=True, type=Path, help="Private output directory outside the repository")
    args = parser.parse_args()
    output = args.output.resolve()
    if output.is_relative_to(HERE.parent):
        parser.error("Choose a private output directory outside the repository")
    output.mkdir(parents=True, exist_ok=True)
    if any(number not in range(1,7) for number in args.figures):
        parser.error("figure numbers must be between 1 and 6")
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(lambda number: render(number, Path(args.source).resolve(), output), args.figures or range(1, 7)))


if __name__ == "__main__":
    main()
