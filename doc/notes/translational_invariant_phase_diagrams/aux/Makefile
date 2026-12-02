# Standalone Technical Theory Note Makefile (Rule 00 sec. 3.1)
SHELL := /bin/bash
NOTE_DIR := $(abspath $(dir $(lastword $(MAKEFILE_LIST)))/..)
DOC := translational_invariant_phase_diagrams
VERSION := v1.0
AUX_DIR := aux
ARCHIVE_DIR := archive_builds
export BIBINPUTS := $(NOTE_DIR)/$(AUX_DIR):$(BIBINPUTS)
export TEXINPUTS := .:$(NOTE_DIR):$(NOTE_DIR)/$(AUX_DIR):$(TEXINPUTS)

.PHONY: pdf clean

pdf:
	@cd "$(NOTE_DIR)" && \
	mkdir -p "$(AUX_DIR)" "$(ARCHIVE_DIR)" && \
	for f in $(DOC)*.pdf; do \
	  [ -e "$$f" ] || continue; \
	  TS=$$(date -r "$$f" +%Y%m%d_%H%M%S); \
	  if [ "$$f" = "$(DOC)_$(VERSION).pdf" ]; then \
	    cp "$$f" "$(ARCHIVE_DIR)/$(DOC)_$(VERSION)_$${TS}.pdf"; \
	  else \
	    mv "$$f" "$(ARCHIVE_DIR)/$${f%.pdf}_$${TS}.pdf"; \
	  fi; \
	done && \
	printf '\\newcommand{\\noteversion}{%s}\n\\newcommand{\\notebuildtime}{%s}\n' \
	  "$(VERSION)" "$$(date '+%Y-%m-%d %H:%M %Z')" > "$(AUX_DIR)/.build_meta.tex" && \
	latexmk -pdf -jobname=$(DOC)_$(VERSION) -auxdir=$(AUX_DIR) -emulate-aux-dir -interaction=nonstopmode -halt-on-error $(DOC).tex

clean:
	@cd "$(NOTE_DIR)" && \
	latexmk -C -jobname=$(DOC)_$(VERSION) -auxdir=$(AUX_DIR) -emulate-aux-dir $(DOC).tex && \
	rm -f $(AUX_DIR)/$(DOC)*.bbl $(AUX_DIR)/$(DOC)*.blg $(AUX_DIR)/.build_meta.tex figures/*.aux
