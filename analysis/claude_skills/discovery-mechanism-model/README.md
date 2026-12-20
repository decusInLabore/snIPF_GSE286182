# discovery-mechanism-model

The project's small, explicit, versioned "living world": the entities and interactions this
analysis is actually committed to. Rules: `SKILL.md`.

    python scripts/build_mechanism_graph.py --input discovery/input --output discovery/work/mechanism
    python scripts/compare_data_literature.py --graph discovery/work/mechanism
    python scripts/fit_dose_response.py --input discovery/input --graph discovery/work/mechanism --column f_dose

Four edge families from the contract alone - CollecTRI TF-target footprints, PROGENy pathway
footprints, ligand-receptor pairs across `group`s, and CLR-transformed group-to-group
dependencies - plus curated literature edges with their PMIDs. The real output is
`disagreements.tsv`: per edge, what the data say, what the literature says, and where they
point different ways. Dose and severity columns are fitted linear, isotonic and free-spline
with subject-grouped CV, so saturation and feedback are labelled, not straightened. Gated at
`medium` (~15k tokens). Every edge is `inferred`; none is ever `measured`.
