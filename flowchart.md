```mermaid
%%{init: {'themeVariables': {'fontSize': '22px'}}}%%
flowchart TD
  Start(["Start / CLI"])
  %% split multiline into two nodes to avoid parser issues
  A_meta["read sample metadata"]
  A_sample(("sample_metadata"))
  Checkpoint[["read/write .checkpoint"]]
  Logging[["init logging / check programs"]]
  Start --> Logging --> A_meta --> A_sample --> Checkpoint

  %% use standalone label nodes instead of subgraph titles (avoids overlap)
  PIPELINE_label["Teacup COWBAT pipeline steps - linear"]
  Checkpoint --> PIPELINE_label

  subgraph PIPELINE
    Q["quality"]
    AS["assemble"]
    T["taxonomy"]
    QR["quality_report"]
    AT["agnostic_typing"]
    STEC["stec"]
  end

  PIPELINE_label --> Q
  Q --> AS --> T --> QR --> AT --> STEC --> End(["End / reports written"])

  QUALITY_label["quality"]
  subgraph QUALITY
    Q1["validate_fastq"]
    Q2["fastqc (raw)"]
    Q3["trim_quality"]
    Q4["fastqc (trimmed)"]
    Q5["error_correction"]
    Q6["fastqc (trimmed_corrected)"]
    Q7["repair_gzip"]
    Q8["confindr (contamination)"]
  end
  Q --> QUALITY_label --> Q1 --> Q2 --> Q3 --> Q4 --> Q5 --> Q6 --> Q7 --> Q8

  ASSEMBLE_label["assemble"]
  subgraph ASSEMBLE
    AS1["SKESA assembly"]
    AS2["AssemblyEvaluation (quast, metrics)"]
    AS3["Prodigal (ORFs)"]
    AS4["Bakta (annotation)"]
  end
  AS --> ASSEMBLE_label --> AS1 --> AS2 --> AS3 --> AS4

  TAXONOMY_label["taxonomy"]
  subgraph TAXONOMY
    T1["MASH (closest ref)"]
    T2["MetaPhlAn (taxonomic profiles)"]
    T3["GTDB-Tk (classification)"]
    T4["16S analyses"]
  end
  T --> TAXONOMY_label --> T1 --> T2 --> T3 --> T4

  QUALITY_REPORT_label["quality_report"]
  subgraph QUALITY_REPORT
    QR1["multiqc aggregation"]
    QR2["write quality_report.tsv"]
  end
  QR --> QUALITY_REPORT_label --> QR1 --> QR2

  AGNOSTIC_label["agnostic_typing"]
  subgraph AGNOSTIC
    AT1["rMLST typing"]
  end
  AT --> AGNOSTIC_label --> AT1

  STEC_label["STEC (per-sample; Escherichia only)"]
  subgraph STEC_PIPE
    S0["subtype STEC sequences"]
  end
  STEC --> STEC_label --> S0

  %% styling: make label nodes look like plain headers
  classDef header fill:#ffffff,stroke:#ffffff,font-weight:700;
  class PIPELINE_label,QUALITY_label,ASSEMBLE_label,TAXONOMY_label,QUALITY_REPORT_label,AGNOSTIC_label,STEC_label header
  classDef info fill:#f9f,stroke:#333,stroke-width:1px;
  class Logging,Checkpoint info