# Temperature filters

The Temperature workspace intersects the selected gene or amplicon region and
organism group. Either selector can stay on its **All** setting. The active
scope shows the number of matched assays out of the catalog total and the number
of primer entries across those assays. An oligo can contribute to several
documented assay entries.

The scope uses the same curated COI, fungal ITS, PR2 18S and documented
animal, fish and plant assays as the Temperature picker. Organism matching uses the
explicit pair-level assignments in those catalogs and in
`primer_pair_organisms.csv`, checked against the marker–organism registry.
**All organism groups** also includes assays without an assignment. The
selection describes documented assay scope. Specificity and recovery vary by
taxon and assay.

The Folmer choice requires a sequence-aligned COI placement with the
between-primer interval wholly within bases 42–699 on `NC_001322.1`. Full
fungal ITS and fungal ITS2 targets follow the curated fungal pilot assay
definitions. Nine documented plant pairs flank ITS2 from a source-reported
5.8S forward site to an LSU reverse site. The shared ITS2 choice selects these
plants and the fungal ITS2-targeted pairs. The Folmer option covers assays with
verified intervals on the Atlas map. Broad gene choices remain available for
assays without comparable subregion evidence.

Reported specimen origin belongs to the geography workspace. The Temperature
workspace uses documented assays and has no selected specimen cohort.
Primer estimates depend on the oligos and chemistry settings.

## Search and session selections

**Find a primer** searches the scoped rows by oligo name, verified synonym,
exact sequence or assay label. A match retains both members of the assay.
The picker and the comparison share those same rows, so the scope count and
the selected temperature result follow the same filters.

**Current session** uses the selections on the Primer map or in the mixer.
Session combinations carry region and organism assignments when their
documented pair identity supports them. A custom oligo with a known marker
can match its full gene filter. Leave the organism selector on **All** to
include unassigned candidates.
