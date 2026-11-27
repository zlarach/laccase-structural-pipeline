PY     := python
CONFIG := config/config.yaml
RES    := results
REF_ID := Q12718
PDB    := $(RES)/structures/1GYC.pdb

.PHONY: all demo clean dock md
all: $(RES)/mutants/mutant_proposals.tsv

$(RES)/family/sequences.fasta:
	@mkdir -p $(dir $@)
	$(PY) scripts/fetch_sequences.py --config $(CONFIG) --fasta $@ \
	  --metadata $(RES)/family/metadata.tsv

$(RES)/family/alignment.fasta: $(RES)/family/sequences.fasta
	$(PY) scripts/align_and_tree.py --fasta $< --outdir $(RES)/family

$(PDB):
	@mkdir -p $(dir $@)
	curl -sL -o $@ https://files.rcsb.org/download/1GYC.pdb

$(RES)/structure/copper_sites.json: $(PDB)
	@mkdir -p $(dir $@)
	$(PY) scripts/copper_sites.py --pdb $< --chain A --out $@

$(RES)/structure/pocket.tsv: $(RES)/structure/copper_sites.json $(RES)/family/alignment.fasta
	$(PY) scripts/pocket_residues.py --pdb $(PDB) --chain A \
	  --copper-sites $< --alignment $(RES)/family/alignment.fasta \
	  --conservation $(RES)/family/conservation.tsv \
	  --reference-id $(REF_ID) --radius 12 --out $@

$(RES)/mutants/mutant_proposals.tsv: $(RES)/structure/pocket.tsv
	$(PY) scripts/design_mutants.py --pocket $< \
	  --alignment $(RES)/family/alignment.fasta --reference-id $(REF_ID) \
	  --reference-fasta $(RES)/family/reference.fasta \
	  --config $(CONFIG) --outdir $(RES)/mutants

dock: $(RES)/structure/copper_sites.json
	$(PY) scripts/prepare_docking.py --config $(CONFIG) --pdb $(PDB) \
	  --copper-sites $< --outdir $(RES)/docking
	bash scripts/run_docking.sh $(RES)/docking

md: $(RES)/docking/receptor.pdb
	bash gromacs/setup.sh $(RES)/docking/receptor.pdb $(RES)/md

# ---- offline end-to-end test on a synthetic, self-consistent system --------
demo:
	$(PY) tests/make_synthetic_system.py /tmp/lac
	$(PY) scripts/copper_sites.py --pdb /tmp/lac/structure.pdb --chain A \
	  --out /tmp/lac/copper_sites.json
	$(PY) scripts/align_and_tree.py --fasta /tmp/lac/family.fasta --outdir /tmp/lac/family
	$(PY) scripts/pocket_residues.py --pdb /tmp/lac/structure.pdb --chain A \
	  --copper-sites /tmp/lac/copper_sites.json \
	  --alignment /tmp/lac/family/alignment.fasta \
	  --conservation /tmp/lac/family/conservation.tsv \
	  --reference-id SYNREF_structure --radius 12 --out /tmp/lac/pocket.tsv
	$(PY) scripts/design_mutants.py --pocket /tmp/lac/pocket.tsv \
	  --alignment /tmp/lac/family/alignment.fasta --reference-id SYNREF_structure \
	  --reference-fasta /tmp/lac/reference.fasta --config $(CONFIG) \
	  --outdir /tmp/lac/mutants

clean:
	rm -rf $(RES) /tmp/lac
