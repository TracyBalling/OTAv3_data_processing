#!/usr/bin/env python3
"""Adds one slide per data source to the alignment deck with its QN histograms from OTAv3_qn_ref (top,
"Ref Genes") and OTAv3_qn_all (bottom, "All Genes"), copying the layout of an existing per-source slide.
Slides go after the last existing per-source slide, in spreadsheet order; sources that already have a
per-source slide (matched on the title) are skipped.
Run from OTAv3_data. Needs python-pptx and openpyxl.
Arguments: input deck, output deck, number of the slide whose layout is copied (default 16).
"""
import copy
import re
import sys
from pathlib import Path

import openpyxl
from pptx import Presentation
from pptx.util import Pt

deck_in = Path(sys.argv[1])
deck_out = Path(sys.argv[2])
template_no = int(sys.argv[3]) if len(sys.argv) > 3 else 16
sources_file = "otav3_data_sources.xlsx"
hist_dirs = {"Ref Genes": Path("OTAv3_qn_ref/histograms"), "All Genes": Path("OTAv3_qn_all/histograms")}


def out_name(ds):
    # As in the R scripts: gsub("[^A-Za-z0-9._-]+", "_", ds)
    return re.sub(r"[^A-Za-z0-9._-]+", "_", ds)


def first_text(slide):
    return next((sh.text_frame.text for sh in slide.shapes if sh.has_text_frame), "")


# A per-source slide has the "Ref Genes" and "All Genes" labels
def is_source_slide(slide):
    return {sh.text_frame.text for sh in slide.shapes if sh.has_text_frame} >= set(hist_dirs)


prs = Presentation(deck_in)
template = prs.slides[template_no - 1]

# Positions from the template: title is the first text box, labels are found by text, and the pictures
# are ordered top to bottom (Ref Genes, All Genes)
title_box = next(sh for sh in template.shapes if sh.has_text_frame)
labels = {sh.text_frame.text: sh for sh in template.shapes if sh.has_text_frame and sh.text_frame.text in hist_dirs}
pics = sorted((sh for sh in template.shapes if sh.shape_type == 13), key=lambda sh: sh.top)
pic_pos = dict(zip(hist_dirs, pics))

wb = openpyxl.load_workbook(sources_file, read_only=True)
rows = wb.worksheets[0].iter_rows(values_only=True)
header = next(rows)
sources = [r[header.index("Data Source Name")] for r in rows if r[header.index("Data Source Name")]]

done = {first_text(s) for s in prs.slides if is_source_slide(s)}
new_ids = []
for ds in sources:
    if ds in done:
        continue
    files = {k: d / f"{out_name(ds)}_QN_histogram.png" for k, d in hist_dirs.items()}
    if not any(f.exists() for f in files.values()):
        print(f"{ds}: no histograms, skipped")
        continue
    slide = prs.slides.add_slide(template.slide_layout)
    # Text boxes are copied from the template so the formatting matches
    for box in [title_box] + list(labels.values()):
        slide.shapes._spTree.append(copy.deepcopy(box._element))
    slide.shapes[0].text_frame.paragraphs[0].runs[0].text = ds
    for k, f in files.items():
        pos = pic_pos[k]
        if f.exists():
            slide.shapes.add_picture(str(f), pos.left, pos.top, pos.width, pos.height)
        else:
            note = slide.shapes.add_textbox(pos.left, pos.top + pos.height // 2, pos.width, Pt(30))
            note.text_frame.text = f"No histogram in {f.parent.parent}"
            print(f"{ds}: no {f}")
    new_ids.append(prs.slides._sldIdLst[-1])
    print(f"{ds}: added")

# Move the new slides to just after the last existing per-source slide (the template or a later one
# with the same Ref/All Genes layout)
sld_ids = prs.slides._sldIdLst
last = template_no - 1
for i, s in enumerate(prs.slides):
    if is_source_slide(s) and sld_ids[i] not in new_ids:
        last = max(last, i)
anchor = sld_ids[last]
for sid in new_ids:
    anchor.addnext(sid)
    anchor = sid

prs.save(deck_out)
print(f"Wrote {len(new_ids)} slides to {deck_out}")
