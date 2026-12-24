# pymacos manual (skeleton, step M0)

*pymacos* manual: Python and MACOS with an AI assistant. It is built with the tools of the mmacos manual
(pandoc, the Lua filters and `reference.docx` of `../macos-manual/tools`, `../mmacos-manual/tools/pins.lua`);
only the regeneration script is its own. Plan: `devnotes/PLAN_PYMACOS_MANUAL.md` (dev branch).

## The five make targets

    make                          # build/pymacosMan.docx and .html
    make pdf                      # build/pymacosMan.pdf (docx to PDF through LibreOffice)
    make transcripts [CH=name]    # regenerate src/transcripts/ and src/media/ from the drivers
    make publish                  # copy build/pymacosMan.pdf to docs/pymacosMan.pdf, the tracked copy
    make clean

`make transcripts PYTHON=<python> PMMAN_PY=<python>` names the Python that runs the script and the Python
that runs the drivers (default `python3`; the drivers need pymacos, numpy and matplotlib).
The tool prints (and heads `build/logs/<name>.log` with) the `PYMACOS_SRC` and `MACOS_HOME` it gave the
driver; `MACOS_HOME` is this repository's `data` folder (`PMMAN_MACOS_HOME` overrides it).

## Adding a chapter

1. Write `src/NN_name.md`; a listing is the marker line `<!-- transcript: NAME -->`, a figure is
   `![](media/NAME.png)` with a `**FIGURE n**` caption beneath, a quoted number is `%pin:NAME%`.
2. Write the driver `tools/transcripts/<chapter>.py`: it speaks through `pmlib.py` (`pm_session`,
   `pm_transcript`, `pm_listing`, `pm_figure`, `pm_pin`, `pm_zero`, `pm_floor`).
3. `make transcripts CH=<chapter>`; the first run records `tools/pins/<chapter>.tsv`. Review it.

## The rule: generated, never typed

Nothing under `src/transcripts/` or `src/media/` is edited by hand. A driver that errors, a pinned number
that moved (five significant figures, or its bound) or a listing that changed beyond the same rule writes
NOTHING; `build/logs/<chapter>.log` holds the run. `--repin` re-records pins on purpose.

## What needs to be installed

pandoc; LibreOffice (for the PDF); a Python with pymacos, numpy and matplotlib; the built MACOS engine
and pymacos (`app/pymacos/README.md`). Tests: `python -m pytest tools/tests` (no engine, no pandoc).
