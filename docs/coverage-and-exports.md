# Coverage and exports · 14 December 2026

[Open Primer Atlas](https://01a0cdbb-4448-22b4-500c-b5329e3b1904.share.connect.posit.cloud/)
and expand **What would you like to investigate?** above the map.

## Which records are included?

| View | Population | Interpretation |
| --- | --- | --- |
| Family gaps | 2,230 inventory families | 572 have at least one assigned, verified record. Of the 1,658 gaps, 446 have a proposed assignment or a separate archive lead. |
| Specimen map | 12,860 retained records, 19 November 2026 | 3,280 have coordinates. Others can still have locality or country information. |
| Aquatic | The same 12,860 records | A six-species review supports habitat labels for 703 records. All other records remain unknown. |
| Taxonomic fit and regional analyses | Reference named in the analysis | Availability and denominators depend on that reference. A missing site or a mismatch does not establish a laboratory outcome. |

**Family gaps** uses a November inventory and a 14 December review.
For example, select **Missing with leads**, **Araneae** and **Madagascar**.
Seven families have an archive lead. The country filter selects families.
Their displayed record and coordinate totals cover all reported origins.
A candidate is outside the verified count until reviewed.

**Specimen map** starts with Madagascar across all groups. Of 49 records,
32 have coordinates at ten positions, three have only a locality and 14
have only a country. The map uses recorded positions. No inferred country
centroids are shown. The external links for 170 reviewed species open
GBIF separately. Worldwide observations do not locate sequenced specimens.

The October public COI release includes 23 display groups. The November
family inventory uses 22. Check the version and row counts for the view you
are exporting. A software update does not replace the active reference.

## Export the intended selection

1. **Overview** exports the current page. For selections spanning pages,
   check the scope displayed beside the export controls.
2. Select rows and open **Compare**. Confirm the number under **Current
   comparison**. SVG keeps editable text, CSV contains the data, and
   **Printable table** saves a standalone HTML file. Tables may contain
   session names and sequences.
3. In **Taxonomic fit**, the heatmap has its own pair selector. Its CSV
   preserves denominators, missing states and underlying numeric values.
   Availability is the proportion of rows that could be evaluated.
4. The **Mix primers** comparison table includes filtered rows without a
   plotted product. See the `in_graphic` column. The fungal atlas table
   lists distinct visible primers even where arrows recur in multiple panels.
5. The selected check report is a session-specific text file. It names
   the entry and reference and omits the sequences.

## Data provenance

The [COI inventory](coi-family-inventory.md) and [geography evidence](coi-specimen-origins.md)
use the archived taxonomy and source records from [NCBI](https://www.ncbi.nlm.nih.gov/genbank/).
The pinned metadata is checked against the accession versions and study
groups. The source and derived hashes are recorded in the repository.
The family review compares [ENA metadata](https://www.ebi.ac.uk/ena/) with
the separate Gurten et al. [Supplement 5](https://doi.org/10.3897/mbmg.10.183708.suppl5)
and [Supplement 8](https://doi.org/10.3897/mbmg.10.183708.suppl8).
Taxon links use the [GBIF Backbone Taxonomy](https://doi.org/10.15468/39omei),
GBIF Secretariat, CC BY 4.0. Multiple records may come from the same
site, study or specimen. Raw review caches, unpublished coordinate repairs
and third-party observation grids are excluded.
