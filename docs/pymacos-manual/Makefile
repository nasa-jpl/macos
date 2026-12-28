# pymacos manual -- Python + MACOS with an AI assistant (devnotes/PLAN_PYMACOS_MANUAL.md).
#
#   make             -> build/pymacosMan.docx + build/pymacosMan.html
#   make pdf         -> build/pymacosMan.pdf   (docx -> PDF via LibreOffice)
#   make transcripts -> regenerate src/transcripts/ and src/media/ from the chapter drivers
#                       tools/transcripts/<chapter>.py (tools/regen_pymacos_transcripts.py; one Python
#                       run per driver; CH=<name> runs one)
#   make reference   -> regenerate src/300_reference.md (SECTION 11) and tools/reference_audit.md from the
#                       docstrings of app/pymacos/src/pymacos and of its design package, with the file names of
#                       the MATLAB design folders (tools/gen_reference.py; no engine needed)
#   make publish     -> ../pymacosMan.pdf, the copy the repository carries at docs/
#   make clean
#
# PYTHON runs the regeneration script; PMMAN_PY is the Python that runs the drivers (it must import
# pymacos, numpy and matplotlib).  Both default to python3.
#
# The pipeline is the MACOS manual's and the mmacos manual's, reused BY REFERENCE: the Lua filters
# (transcript markers, pins, section numbering + cross-references, figure captions), reference.docx, the
# CSS and the docx -> PDF step.  Only the transcript generator and the reference generator are this manual's own.  Section order is the
# lexical order of src/*.md; figures live in src/media/.

PANDOC     ?= pandoc
PYTHON     ?= python3
PMMAN_PY   ?= $(PYTHON)
MANUAL     := ../macos-manual
MANTOOLS   := $(MANUAL)/tools
MMTOOLS    := ../mmacos-manual/tools
REFDOC     := $(MANUAL)/reference.docx
BUILD      := build
SRC        := $(sort $(wildcard src/[0-9]*.md))
TRANSCRIPTS := $(wildcard src/transcripts/*.md)
MEDIA      := $(wildcard src/media/*)
TITLE      := pymacos Manual

PANDOC_OPTS := --resource-path=src --toc --toc-depth=3 --metadata title="$(TITLE)"
DOCX_OPTS  := --resource-path=src

# pins.lua (the mmacos manual's): %pin:NAME% in the prose -> the number the chapter's driver produced
NUMBER     := --lua-filter=$(MANTOOLS)/include_transcripts.lua --lua-filter=$(MMTOOLS)/pins.lua \
              --lua-filter=$(MANTOOLS)/number_sections.lua --lua-filter=$(MANTOOLS)/figure_captions.lua
FILTERS    := $(MANTOOLS)/include_transcripts.lua $(MMTOOLS)/pins.lua $(MANTOOLS)/number_sections.lua \
              $(MANTOOLS)/figure_captions.lua src/transcripts/pins.tsv

.PHONY: all docx html pdf transcripts reference publish clean

all: docx html

docx: $(BUILD)/pymacosMan.docx
html: $(BUILD)/pymacosMan.html
pdf:  $(BUILD)/pymacosMan.pdf

$(BUILD)/pymacosMan.docx: $(SRC) $(TRANSCRIPTS) $(MEDIA) $(REFDOC) $(FILTERS) | $(BUILD)
	$(PANDOC) $(DOCX_OPTS) $(NUMBER) --reference-doc=$(REFDOC) -o $@ $(SRC)

$(BUILD)/pymacosMan.html: $(SRC) $(TRANSCRIPTS) $(MEDIA) $(FILTERS) $(MANTOOLS)/manual.css | $(BUILD)
	$(PANDOC) $(PANDOC_OPTS) $(NUMBER) --standalone --embed-resources --mathml \
	  --css $(MANTOOLS)/manual.css -o $@ $(SRC)

$(BUILD)/pymacosMan.pdf: $(BUILD)/pymacosMan.docx
	python3 $(MANTOOLS)/docx2pdf.py $< $@

transcripts:
	PMMAN_PY=$(PMMAN_PY) $(PYTHON) tools/regen_pymacos_transcripts.py $(CH)

reference:
	$(PYTHON) tools/gen_reference.py

# publish: the PDF the repository carries at docs/, beside the other manuals.  Refresh it before a
# push that changes the manual.
publish: $(BUILD)/pymacosMan.pdf
	cp $(BUILD)/pymacosMan.pdf ../pymacosMan.pdf

$(BUILD):
	mkdir -p $@

clean:
	rm -rf $(BUILD)
