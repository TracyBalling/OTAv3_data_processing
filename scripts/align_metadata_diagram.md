# align_metadata.R flow

```mermaid
flowchart TD
  subgraph IN[Inputs]
    SS[otav3_data_sources.xlsx<br/>Data Source Name, Data Category, Metadata Path,<br/>optional Cancer_Type / Tumor_Normal]
    EXP[expr_dir aligned Rdata<br/>sample IDs per source]
    MD[Metadata files per source<br/>cBioPortal, xlsx, csv, OTAv2 metadata]
    REF[reference_files<br/>column_mapping_12042026.csv<br/>core_candidates.csv<br/>value_mappings.csv<br/>OTAv3_metadata_model_v1.xlsx]
    OPT[meta_opts in script<br/>key, reader, extra_paths,<br/>id_derived, core fixes]
  end

  SS --> LOOP
  EXP --> LOOP
  REF --> PREP[Read references<br/>read_column_ref: reviewed OTAv3_column mapping<br/>read_ref_defaults: default rows<br/>core_candidates: candidate columns per core column]
  PREP --> LOOP

  subgraph LOOP[For each data source]
    direction TB
    A[Load expression sample IDs] --> B[attach_meta: join each metadata file<br/>on best matching ID column / key<br/>=> joined_meta, cols table]
    OPT -.-> B
    MD --> B
    B --> C[Candidate columns per core column<br/>reference columns first, then core_candidates]
    C --> D[harmonize: pick core columns<br/>Cohort, Tissue_Origin, Sample_Type, Tumor_Normal,<br/>Cancer_Type, Sex, Age, ...]
    D --> D1{No metadata value?}
    D1 -- yes --> D2[Defaults: spreadsheet Data Category / Data Source Name,<br/>spreadsheet or reference Cancer_Type / Tumor_Normal<br/>Derived: Tissue_Origin from Cancer_Type,<br/>values from Sample_ID id_derived]
    D1 -- no --> E
    D2 --> E[map_reference: merge reference-mapped columns<br/>harmonize_values, mismatches across columns]
    E --> F[ota: OTAv3 metadata for the source]
    F --> G[Trace raw columns and values<br/>trace_source, trace_rows, default_rows,<br/>id_derived => mapping rows and used columns]
  end

  F --> OUT1[green/ or red/ source_metadata.tsv]
  LOOP --> COMB[Combine all sources: sample_meta]
  COMB --> OUT2[summary_files/OTAv3_meta.csv]
  LOOP --> OUT3[summary_files/mapping_files/*_mapping.tsv<br/>data_source, file, raw_column, raw_value, clean_value, n_sample]
  LOOP --> OUT4[summary_files/column_mapping.tsv<br/>metadata_report.tsv, value_mismatches.tsv]
  COMB --> OUT5[tissue_origin_by_data_source.tsv<br/>otav2_overlap / coverage / missing_from_otav3<br/>duplicated_sample_ids.tsv]
  COMB --> OUT6[missing_values_by_column.tsv<br/>required first, plus raw columns per data source]
  REF --> OUT6
```

## Value precedence for each OTAv3 column

```mermaid
flowchart LR
  R[1. Reference-mapped metadata columns] --> C[2. core_candidates columns<br/>if use_candidates]
  C --> S[3. Defaults:<br/>spreadsheet, then reference default row]
  S --> I[4. Derived:<br/>from Cancer_Type or Sample_ID]
  I --> N[5. Empty = shown as none]
```
