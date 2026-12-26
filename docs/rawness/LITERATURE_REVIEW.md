# Literature review: auditing the "rawness" of public aDNA reads

Survey date: December 2026; statements about GAIA and the unverified items in §6 rechecked on 24 Dec 2026. Scope: deposition standards for ancient DNA (aDNA) data, pipelines and QC tools, provenance and FAIR, LLM/agent metadata curation, and earlier audits of whether archived reads are raw.

Verification policy: every entry in the reference table has a PMID and/or DOI that appeared in a PubMed or web-search result during this survey. Entries marked **(web)** were confirmed only through web search, not PubMed. Section 6 lists the items I could not verify.

---

## 1. State of the art by theme

### 1.1 aDNA data-sharing and deposition standards

- **Sharing rates are high, but sharing quality is not.** Anagnostou et al. (2015) found close to 100% data sharing across 162 human aDNA papers. They also noted that wide sharing "does not necessarily coincide" with practices that make data findable and reusable. That is the gap the auditor targets.
- **The key recent paper is Bergström (2024, *Sci Data*).** It surveyed 42 ancient-genomics studies. Half archived incomplete data, and none met every best-practice criterion. Only 20 of the 42 archived raw reads; the rest archived only reads that aligned to a reference. Of 29 capture studies, only 10 archived raw reads. Its six recommendations are:
  1. Archive all reads, not only mapped ones.
  2. Archive alignments as secondary "analysis" files.
  3. Give correct experiment, library and run metadata.
  4. Give informative sample metadata.
  5. Archive low-coverage and negative experiments too.
  6. Document archiving choices in the paper, and peer-review them.

  It also warns of the specific trap the auditor detects. ENA turns a submitted BAM into "generated" FASTQ, and users can mistake that FASTQ for raw data even when unmapped reads were removed. Mapped-only deposits also make the original reference bias irreversible. Günther & Nettelblad (2019) and Oliva et al. (2021) quantify that bias.
- **Reporting standards (2025).** Souilmi et al. (2025, *AJHG*) recommends minimum reporting standards for paleogenomic analyses that are compatible with FAIR and CARE, including standardised formats, "amendments to standard metadata formats", and a reporting checklist covering sample preparation and analysis workflows. It is a reporting standard and does not detect anything automatically.
- **Curated compendia.** These sit downstream of the archives and work on genotypes, not reads:
  - AADR (Mallick et al. 2024, *Sci Data*): curated genotypes at about 1.24M SNPs for more than 10,000 individuals.
  - Poseidon (Schmid et al., eLife reviewed preprint; bioRxiv 2024): packages genotype, context and bibliography data. It has three archives: the Community Archive, the Minotaur Archive (PMA) and the AADR Archive.
  - Minotaur: the Poseidon workflow that re-downloads INSDC raw data and re-runs nf-core/eager on it with standard parameters. It is the closest existing consumer of the auditor's verdicts. If the auditor flags a "raw" ENA run as a BAM-derived mapped-only export, any Minotaur package built from it inherits that problem.
- **Community metadata (SPAAM).**
  - AncientMetagenomeDir (Fellows Yates et al. 2021, *Sci Data*): community-curated sample tables with automated validation.
  - AMDirT (Borry et al. 2024, *F1000Research*): extends AncientMetagenomeDir to library-level metadata for more than 6,000 libraries. It explicitly reports common errors made during data upload, the nearest published precedent for archive-level curation flags.
  - MInAS ("Minimum Information about any Ancient Sequence"): a Genomic Standards Consortium (GSC) project building a MIxS extension for aDNA. Zenodo schema releases run from v0.6.2 (2025) to v0.9.1 (May 2026) and are still labelled draft. I found no peer-reviewed paper (see §6).
- **Ethics and governance.** Alpaslan-Roodenberg et al. (2021, *Nature*) set five global guidelines, one of which covers data availability. Harney et al. (2023, *AJHG*) and Kowal et al. (2023, *HGG Adv*) add community-consent limits. Any automated re-sharing or flagging has to respect these.

### 1.2 Pipelines and tools

- **End-to-end aDNA pipelines.**
  - nf-core/eager (Fellows Yates et al. 2021, *PeerJ*), built on Nextflow and nf-core.
  - PALEOMIX (Schubert et al. 2014).
  - mapache (Neuenschwander et al. 2023, Snakemake).
  - GenErode (Kutschera et al. 2022).
  - DNAharvester (Sharif et al. 2026, Nextflow).
  - aMeta (Pochon et al. 2023) for ancient metagenomics; nf-core/mag (Krakau et al. 2022) for metagenome assembly.

  All of them assume their input really is raw, or at least that its processing state is known. None checks this before running. nf-core/eager accepts both FASTQ and BAM input, and a BAM is converted back to reads, so a mapped-only BAM-derived FASTQ looks the same as raw data at the samplesheet level.
- **Trimming and merging.** AdapterRemoval v2 (Schubert et al. 2016), leeHom (Renaud et al. 2014) and fastp (Chen et al. 2018). Each leaves its own signature: collapsed-read prefixes, length floors such as `--minlength`, and no adapter left in the reads. Kircher (2012) describes standard aDNA read processing.
- **Damage tools.** mapDamage2 (Jónsson et al. 2013), PMDtools (Skoglund et al. 2014), DamageProfiler (Neukamm et al. 2021) and PyDamage (Borry et al. 2021). PMDtools-style selection by PMD score makes deamination look stronger than it is: terminal C→T near saturation together with a depleted low-damage tail. That is a detectable signature of PMD-selected exports.
- **QC aggregation.** fastp and MultiQC (Ewels et al. 2016). FastQC has no journal paper (see §6). These tools report length, quality and adapter-content distributions, but they never reach a verdict on whether the reads are raw.
- **Sample identity and relatedness.**
  - READ (Monroy Kuhn et al. 2018), KIN (Popli et al. 2023) and NgsRelate v1/v2 (Korneliussen & Moltke 2015; Hanghøj et al. 2019) for low-coverage aDNA.
  - NGSCheckMate (Lee et al. 2017) and Somalier (Pedersen et al. 2020) for sample swaps in modern data.

  Any of these can confirm that an export and a new raw download come from the same individual, which matters when the two are mixed.
- **Duplicate and containment detection.** Mash (Ondov et al. 2016), sourmash (Pierce et al. 2019) and FracMinHash (Irber et al. 2022 preprint; Hera et al. 2023, *Genome Res*). FracMinHash *containment* can test cheaply whether run A's reads are a subset of run B's, for example a mapped-only export inside a full raw run. In transcriptomics, Waldron et al. (2016) showed that hidden duplicates bias re-analysis ("doppelgänger effect").

### 1.3 Provenance and FAIR

- **FAIR principles and evaluators.**
  - FAIR principles: Wilkinson et al. 2016.
  - FAIR maturity indicators and an automated evaluator: Wilkinson et al. 2019.
  - F-UJI: Devaraju & Huber 2021, *Patterns*.

  These evaluators score *metadata* objects (identifiers, licences, vocabularies). They cannot tell whether the data payload matches what its metadata claims. The F-UJI authors themselves say some criteria need human judgement and that the automated tests only check the "surface". A rawness verdict is a content-level reusability signal (FAIR R1.2, provenance). GAIA records it in the metadata; its FAIR score does not use it yet.
- **Provenance models.**
  - W3C PROV-O (Recommendation, 30 April 2013).
  - RO-Crate (Soiland-Reyes et al. 2022, *Data Science*).
  - Workflow Run RO-Crate (Leo et al. 2024, *PLoS One*).
  - Ott et al. (2026), on combining computational and experimental provenance in RO-Crate.

  nf-core and Nextflow can emit WRROC, so an auditor verdict could be attached as a `prov:Entity` with `prov:wasDerivedFrom` and `wasAttributedTo` (submitter vs archive) inside the run crate.
- **Archive behaviour.**
  - ENA keeps "submitted files" separate from "generated files". Generated FASTQ rewrites read headers from the run accession and spot index, and FASTQ is not generated for some BAM/CRAM types. Source: the ENA documentation, plus the ENA 2023 and 2024 *NAR* updates.
  - NCBI SRA Lite (NCBI documentation and a 2022 NCBI Insights post) replaces per-base qualities with a per-read pass/reject flag, which becomes uniform Q30 or Q3. That is an archive-side change. The "Normalized" format keeps the original qualities.

  Katz et al. (2022) describe SRA's growth and storage pressures. These archive-side changes are exactly why the auditor has to separate "submitter processed" from "archive transformed".
- **Data-reuse failures.**
  - Ioannidis et al. (2009): most published microarray analyses could not be reproduced.
  - Eckert et al. (2020): 20% of published metagenomes were unavailable.
  - Sielemann et al. (2020): risks of reusing public sequence data.
  - Gonçalves & Musen (2019): highly variable BioSample metadata quality.
  - Steinegger & Salzberg (2020) and Breitwieser et al. (2019): contamination spreads through public databases.

### 1.4 LLM and agent-based metadata curation (2023–2026)

- **Before LLMs.** Rule and NLP pipelines such as MetaSRA (Bernstein et al. 2017) mapped SRA sample metadata to ontologies.
- **LLM approaches since 2024.**
  - SPIRES/OntoGPT (Caufield et al. 2024): zero-shot, schema-guided extraction with ontology grounding.
  - GPT-4 plus CEDAR templates for BioSample standardisation (Sundaram et al. 2024, *AMIA*; Sundaram et al. 2026, *GigaScience*, "Toward total recall").
  - LLM extraction of cell-line and gene terms from BioSample, benchmarked against ChIP-Atlas manual curation (Ikeda et al. 2025, *GigaScience*).
  - Fine-tuned GPT vs text2term for ontology annotation of CLO, CL, UBERON and BTO (Riquelme-García et al. 2025, *CSBJ*). Recall was high (88–97%) but precision only moderate (47–64%), so expert review is still needed.
  - Microbiome sample-origin classification (Gaio et al. 2026, *GigaScience*).
  - SRA cancer RNA-seq metadata reconstruction (Metappuccino; Hak et al. 2026, *Bioinformatics*).
  - ChIP-seq GEO metadata (CistromeMeta; Piccaro et al. 2026, *Bioinformatics*).
  - Agentic retrieval and reanalysis of published omics data (Hutton et al. 2026, arXiv; PMID only).
- **Common pattern.** These systems curate *descriptive* metadata: tissue, cell line, disease, organism. None I found checks *technical* metadata against the data itself, such as library layout, processing state or quality-score encoding. None works in aDNA. This is GAIA's point of difference: it combines deterministic content checks (the Rawness and Consistency Auditors) with LLM and ontology curation, and no LLM takes part in a technical verdict.

### 1.5 Earlier audits of read "rawness" and the risk of mixing processed with raw reads

- **No peer-reviewed tool or study that infers, from read content, whether public FASTQ is raw.** This holds for aDNA and for genomics generally. Neither PubMed nor web searches turned one up. Trimmed vs untrimmed is answered only informally, in forum posts (Biostars) about read-length distributions and adapter content.
- **Closest published precedents.**
  - Bergström 2024: manual, per-study survey of what was archived. It does not inspect read content.
  - AMDirT 2024: catalogues metadata upload errors.
  - Anagnostou 2015: sharing rates.
  - Waldron 2016: hidden duplicates.
  - Günther & Nettelblad 2019 and Oliva et al. 2021: they explain the harm. Reads already filtered against one reference carry that reference's bias, so pooling them with newly downloaded raw reads creates per-library heterogeneity in bias and damage. Rohland et al. (2022) also show that mixing assays (1240k vs Twist) creates artefacts that must be modelled. Mixing processing states is a direct analogue.
- **Conclusion.** The diagnosis (what processing was done), the attribution (submitter vs archive) and the guard (stop eager when states mix) have no direct prior art that I could find.

---

## 2. Key references

| # | Citation | Year | PMID / DOI | Relevance |
|---|---|---|---|---|
| 1 | Bergström A. Improving data archiving practices in ancient genomics. *Sci Data* 11:754 | 2024 | PMID 38987254; 10.1038/s41597-024-03563-y | Main motivating evidence: only 20/42 studies archived raw reads; ENA BAM→FASTQ trap; six recommendations |
| 2 | Souilmi Y et al. Lessons learned: Recommendations for reproducible paleogenomic data analyses. *Am J Hum Genet* 112:2830–2841 | 2025 | PMID 41197624; 10.1016/j.ajhg.2025.10.011 | 2025 AJHG reporting standard (FAIR+CARE, metadata amendments, checklist); the auditor can enforce part of it |
| 3 | Anagnostou P et al. When data sharing gets close to 100%… *PLoS One* 10:e0121409 | 2015 | PMID 25799293; 10.1371/journal.pone.0121409 | aDNA data-sharing audit; data shared but not always in reusable form |
| 4 | Mallick S et al. The Allen Ancient DNA Resource (AADR). *Sci Data* 11:182 | 2024 | PMID 38341426; 10.1038/s41597-024-03031-7 | Curated genotype compendium; raw-data formats "differ" |
| 5 | Schmid C et al. Poseidon – a framework for archaeogenetic human genotype data management. eLife reviewed preprint RP98317 / bioRxiv | 2024 | 10.1101/2024.04.12.589180 **(web)** | Poseidon packages and Minotaur Archive (eager reprocessing of INSDC data) |
| 6 | Fellows Yates JA et al. AncientMetagenomeDir. *Sci Data* 8:31 | 2021 | PMID 33500403; 10.1038/s41597-021-00816-y | SPAAM community-curated metadata with automated checks |
| 7 | Borry M et al. Facilitating … ancient metagenomic data with AMDirT. *F1000Research* 12:926 | 2023/24 | PMID 39262445; 10.12688/f1000research.134798.2 | Library-level metadata; reports common upload errors |
| 8 | Alpaslan-Roodenberg S et al. Ethics of DNA research on human remains: five globally applicable guidelines. *Nature* 599:41 | 2021 | PMID 34671160; 10.1038/s41586-021-04008-x | Ethical and data-availability framing |
| 9 | Harney É et al. Ethical considerations when co-analyzing ancient DNA and data from private genetic databases. *AJHG* | 2023 | PMID 37541241; 10.1016/j.ajhg.2023.06.011 | Data-reuse governance |
| 10 | Kowal E et al. Community partnerships are fundamental to ethical ancient DNA research. *HGG Adv* | 2023 | PMID 37101579; 10.1016/j.xhgg.2022.100161 | CARE and community consent context |
| 11 | Fellows Yates JA et al. Reproducible, portable, and efficient ancient genome reconstruction with nf-core/eager. *PeerJ* 9:e10947 | 2021 | PMID 33777521; 10.7717/peerj.10947 | Target pipeline for the pre-eager guard |
| 12 | Ewels PA et al. The nf-core framework for community-curated bioinformatics pipelines. *Nat Biotechnol* 38:276 | 2020 | PMID 32055031; 10.1038/s41587-020-0439-x | Route for module/subworkflow contribution |
| 13 | Di Tommaso P et al. Nextflow enables reproducible computational workflows. *Nat Biotechnol* 35:316 | 2017 | PMID 28398311; 10.1038/nbt.3820 | Workflow engine |
| 14 | Schubert M et al. … PALEOMIX. *Nat Protoc* 9:1056 | 2014 | PMID 24722405; 10.1038/nprot.2014.063 | Alternative aDNA pipeline |
| 15 | Neuenschwander S et al. Mapache. *Bioinformatics* 39 | 2023 | PMID 36637197; 10.1093/bioinformatics/btad028 | Snakemake aDNA (re)mapping pipeline |
| 16 | Sharif et al. DNAharvester. *Bioinformatics* 42 | 2026 | PMID 42886518; 10.1093/bioinformatics/btag782 | Recent Nextflow aDNA pipeline; also assumes known input state |
| 17 | Kutschera VE et al. GenErode. *BMC Bioinformatics* | 2022 | PMID 35698034; 10.1186/s12859-022-04757-0 | Historical/aDNA genome-erosion pipeline |
| 18 | Pochon Z et al. aMeta. *Genome Biol* 24:242 | 2023 | PMID 37872569; 10.1186/s13059-023-03083-9 | Ancient metagenomic workflow |
| 19 | Krakau S et al. nf-core/mag. *NAR Genom Bioinform* 4:lqac007 | 2022 | PMID 35118380; 10.1093/nargab/lqac007 | nf-core metagenomics pipeline |
| 20 | Jónsson H et al. mapDamage2.0. *Bioinformatics* 29:1682 | 2013 | PMID 23613487; 10.1093/bioinformatics/btt193 | Damage parameters; basis for PMD-selection signatures |
| 21 | Skoglund P et al. Separating endogenous ancient DNA from modern day contamination… (PMDtools). *PNAS* 111:2229 | 2014 | PMID 24469802; 10.1073/pnas.1318934111 | PMD-score selection, a processing type to detect |
| 22 | Neukamm J et al. DamageProfiler. *Bioinformatics* 37:3652 | 2021 | PMID 33890614; 10.1093/bioinformatics/btab190 | Damage profiling used in eager |
| 23 | Borry M et al. PyDamage. *PeerJ* 9:e11845 | 2021 | PMID 34395085; 10.7717/peerj.11845 | Contig-level damage authentication |
| 24 | Schubert M et al. AdapterRemoval v2. *BMC Res Notes* 9:88 | 2016 | PMID 26868221; 10.1186/s13104-016-1900-2 | Trimming/merging signatures (collapsed reads, min-length) |
| 25 | Renaud G et al. leeHom. *Nucleic Acids Res* 42:e141 | 2014 | PMID 25100869; 10.1093/nar/gku699 | aDNA adapter trimming/merging |
| 26 | Kircher M. Analysis of high-throughput ancient DNA sequencing data. *Methods Mol Biol* 840 | 2012 | PMID 22237537; 10.1007/978-1-61779-516-9_23 | Standard aDNA read processing steps |
| 27 | Chen S et al. fastp. *Bioinformatics* 34:i884 | 2018 | PMID 30423086; 10.1093/bioinformatics/bty560 | FASTQ QC/trimming |
| 28 | Ewels P et al. MultiQC. *Bioinformatics* 32:3047 | 2016 | PMID 27312411; 10.1093/bioinformatics/btw354 | QC aggregation; possible report target for auditor |
| 29 | Monroy Kuhn JM et al. READ. *PLoS One* 13:e0195491 | 2018 | PMID 29684051; 10.1371/journal.pone.0195491 | aDNA kinship/identity |
| 30 | Popli D et al. KIN. *Genome Biol* 24:10 | 2023 | PMID 36650598; 10.1186/s13059-023-02847-7 | Low-coverage aDNA relatedness |
| 31 | Korneliussen TS, Moltke I. NgsRelate. *Bioinformatics* 31:4009 | 2015 | PMID 26323718; 10.1093/bioinformatics/btv509 | GL-based relatedness |
| 32 | Hanghøj K et al. ngsRelateV2. *GigaScience* 8:giz034 | 2019 | PMID 31042285; 10.1093/gigascience/giz034 | Relatedness with inbreeding |
| 33 | Lee S et al. NGSCheckMate. *Nucleic Acids Res* 45:e103 | 2017 | PMID 28369524; 10.1093/nar/gkx193 | Sample-identity validation across data types |
| 34 | Pedersen BS et al. Somalier. *Genome Med* 12:62 | 2020 | PMID 32664994; 10.1186/s13073-020-00761-2 | Sketch-based identity/relatedness |
| 35 | Ondov BD et al. Mash. *Genome Biol* 17:132 | 2016 | PMID 27323842; 10.1186/s13059-016-0997-x | MinHash distance for duplicate detection |
| 36 | Pierce NT et al. Large-scale sequence comparisons with sourmash. *F1000Research* 8:1006 | 2019 | PMID 31508216; 10.12688/f1000research.19675.1 | FracMinHash/containment for subset detection |
| 37 | Hera MR et al. Deriving confidence intervals for mutation rates … using FracMinHash. *Genome Res* 33:1061 | 2023 | PMID 37344105; 10.1101/gr.277651.123 | Corrected FracMinHash containment estimator |
| 38 | Irber L et al. Lightweight compositional analysis of metagenomes with FracMinHash… bioRxiv | 2022 | 10.1101/2022.01.11.475838 **(web, preprint)** | FracMinHash definition |
| 39 | Günther T, Nettelblad C. The presence and impact of reference bias… *PLoS Genet* 15:e1008302 | 2019 | PMID 31348818; 10.1371/journal.pgen.1008302 | Why mapped-only exports bias downstream analyses |
| 40 | Oliva A et al. Systematic benchmark of ancient DNA read mapping. *Brief Bioinform* 22 | 2021 | PMID 33834210; 10.1093/bib/bbab076 | Mapping/MAPQ choices change bias; mixing states matters |
| 41 | Rohland N et al. Three assays for in-solution enrichment of ancient human DNA… *Genome Res* 32:2068 | 2022 | PMID 36517229; 10.1101/gr.276728.122 | Mixing technical batches creates artefacts |
| 42 | Wilkinson MD et al. The FAIR Guiding Principles. *Sci Data* 3:160018 | 2016 | PMID 26978244; 10.1038/sdata.2016.18 | FAIR (R1.2 provenance) |
| 43 | Wilkinson MD et al. Evaluating FAIR maturity through a scalable, automated, community-governed framework. *Sci Data* 6:174 | 2019 | PMID 31541130; 10.1038/s41597-019-0184-5 | FAIR maturity indicators/evaluator |
| 44 | Devaraju A, Huber R. An automated solution for measuring the progress toward FAIR research data (F-UJI). *Patterns* 2:100370 | 2021 | PMID 34820651; 10.1016/j.patter.2021.100370 | Automated FAIR scoring; metadata-only |
| 45 | Soiland-Reyes S et al. Packaging research artefacts with RO-Crate. *Data Science* 5:97–138 | 2022 | 10.3233/DS-210053 **(web)** | Packaging format for provenance |
| 46 | Leo S et al. Recording provenance of workflow runs with RO-Crate. *PLoS One* 19:e0309210 | 2024 | PMID 39255315; 10.1371/journal.pone.0309210 | Workflow Run RO-Crate |
| 47 | Ott et al. Fusion of computational and experimental provenance in RO-Crate. *J Integr Bioinform* | 2026 | PMID 42400369; 10.1515/jib-2025-0050 | Lab and compute provenance in one crate |
| 48 | W3C. PROV-O: The PROV Ontology. W3C Recommendation, 30 Apr 2013 | 2013 | https://www.w3.org/TR/2013/REC-prov-o-20130430/ **(web)** | Vocabulary for submitter vs archive attribution |
| 49 | Leinonen R et al. The European Nucleotide Archive. *Nucleic Acids Res* 39:D28 | 2011 | PMID 20972220; 10.1093/nar/gkq967 | ENA architecture |
| 50 | Leinonen R et al. The sequence read archive. *Nucleic Acids Res* 39:D19 | 2011 | PMID 21062823; 10.1093/nar/gkq1019 | SRA submission levels and formats |
| 51 | Yuan D et al. The European Nucleotide Archive in 2023. *Nucleic Acids Res* 52:D92 | 2024 | PMID 37956313; 10.1093/nar/gkad1067 | ENA FAIRness work; third-party curations attached to records |
| 52 | O'Cathail C et al. The European Nucleotide Archive in 2024. *Nucleic Acids Res* 53:D49 | 2025 | PMID 39558171; 10.1093/nar/gkae975 | Current ENA services |
| 53 | Katz K et al. The Sequence Read Archive: a decade more of explosive growth. *Nucleic Acids Res* 50:D387 | 2022 | PMID 34850094; 10.1093/nar/gkab1053 | SRA scale and storage (context for SRA Lite) |
| 54 | NCBI. SRA Data Formats (Normalized vs SRA Lite) documentation; NCBI Insights "SRA data distribution" (15 Dec 2022) | 2022 | https://www.ncbi.nlm.nih.gov/sra/docs/sra-data-formats/ **(web, no DOI)** | Archive-side quality stripping (uniform Q30/Q3) |
| 55 | ENA. Files Generated by the Archive (docs) | n.d. | https://ena-docs.readthedocs.io/en/latest/faq/archive-generated-files.html **(web, no DOI)** | Submitted vs generated files; BAM→FASTQ |
| 56 | Gonçalves RS, Musen MA. The variable quality of metadata about biological samples… *Sci Data* 6:190021 | 2019 | PMID 30778255; 10.1038/sdata.2019.21 | BioSample metadata quality |
| 57 | Bernstein MN et al. MetaSRA. *Bioinformatics* 33:2914 | 2017 | PMID 28535296; 10.1093/bioinformatics/btx334 | Pre-LLM ontology normalisation of SRA metadata |
| 58 | Caufield JH et al. SPIRES (OntoGPT). *Bioinformatics* 40:btae104 | 2024 | PMID 38383067; 10.1093/bioinformatics/btae104 | Schema-guided LLM extraction with ontology grounding |
| 59 | Sundaram SS et al. Structured knowledge base enhances effective use of LLMs for metadata curation. *AMIA Annu Symp Proc* | 2024 | PMID 40417549 (no DOI in record) | GPT-4 + CEDAR templates on BioSample |
| 60 | Sundaram SS et al. Toward total recall: Enhancing data FAIRness through AI-driven metadata standardization. *GigaScience* 15 | 2026 | PMID 41773962; 10.1093/gigascience/giag019 | LLM + templates → FAIR improvement |
| 61 | Ikeda S et al. Extraction of biological terms using LLMs enhances the usability of metadata in the BioSample database. *GigaScience* | 2025 | PMID 40549542; 10.1093/gigascience/giaf070 | LLM curation against a manual gold standard |
| 62 | Riquelme-García A et al. Annotation of biological samples data to standard ontologies with support from LLMs. *CSBJ* 27:2155 | 2025 | PMID 40510764; 10.1016/j.csbj.2025.05.020 | LLM vs text2term ontology mapping; precision limits |
| 63 | Gaio D et al. Enhanced semantic classification of microbiome sample origins using LLMs. *GigaScience* | 2026 | PMID 41677795; 10.1093/gigascience/giag015 | LLM curation of submitter metadata |
| 64 | Hak et al. Metappuccino: LLM-driven reconstruction of SRA metadata for cancer research. *Bioinformatics* | 2026 | PMID 42057294; 10.1093/bioinformatics/btag166 | LLM SRA metadata reconstruction |
| 65 | Piccaro et al. CistromeMeta: LLM-powered ChIP-seq metadata extraction. *Bioinformatics* | 2026 | PMID 42287723; 10.1093/bioinformatics/btag380 | LLM GEO metadata extraction |
| 66 | Hutton et al. Omics Data Discovery Agents… *arXiv* | 2026 | PMID 42539124 (no DOI in record) | Agentic retrieval/reanalysis of published omics data |
| 67 | Ioannidis JPA et al. Repeatability of published microarray gene expression analyses. *Nat Genet* 41:149 | 2009 | PMID 19174838; 10.1038/ng.295 | Classic data-reuse failure |
| 68 | Eckert EM et al. Every fifth published metagenome is not available to science. *PLoS Biol* 18:e3000698 | 2020 | PMID 32243442; 10.1371/journal.pbio.3000698 | Data-availability audit (sequence data) |
| 69 | Sielemann K et al. The reuse of public datasets in the life sciences: potential risks and rewards. *PeerJ* 8:e9954 | 2020 | PMID 33024631; 10.7717/peerj.9954 | Reuse risks for public sequence data |
| 70 | Waldron L et al. The Doppelgänger Effect: Hidden duplicates in databases of transcriptome profiles. *JNCI* 108 | 2016 | PMID 27381624; 10.1093/jnci/djw146 | Duplicate detection precedent |
| 71 | Steinegger M, Salzberg SL. Terminating contamination… *Genome Biol* 21:115 | 2020 | PMID 32398145; 10.1186/s13059-020-02023-1 | Database-scale content audit precedent |
| 72 | Breitwieser FP et al. Human contamination in bacterial genomes has created thousands of spurious proteins. *Genome Res* 29:954 | 2019 | PMID 31064768; 10.1101/gr.245373.118 | Content audit of public archives |
| 73 | Pääbo S et al. Genetic analyses from ancient DNA. *Annu Rev Genet* 38:645 | 2004 | PMID 15568989; 10.1146/annurev.genet.37.110801.143214 | Classic aDNA authenticity criteria |
| 74 | Orlando L et al. Ancient DNA analysis. *Nat Rev Methods Primers* 1:14 | 2021 | 10.1038/s43586-020-00011-0 **(web)** | aDNA methods primer |
| 75 | Danecek P et al. Twelve years of SAMtools and BCFtools. *GigaScience* 10(2):giab008 | 2021 | PMID 33590861; 10.1093/gigascience/giab008 | Tools behind many mapped-read exports |
| 76 | Langille MGI et al. "Available upon request": not good enough for microbiome data! *Microbiome* 6:8 | 2018 | PMID 29321060; 10.1186/s40168-017-0394-z | Data availability in a neighbouring field |

---

## 3. Gap and contribution

### 3.1 The gap

From the literature above:

- The community *recommends* depositing raw reads (Bergström 2024; Souilmi 2025).
- Curated resources *assume* the reads they pull are raw (AADR, Poseidon/Minotaur, AncientMetagenomeDir/AMDirT).
- Pipelines *consume* whatever they are given (eager, PALEOMIX, mapache, DNAharvester).
- FAIR evaluators *score metadata, not content* (F-UJI, FAIR maturity indicators).
- LLM curators *normalise descriptive fields* (SPIRES, CEDAR+GPT-4, BioSample/GEO extractors).

**Nothing checks, from the reads themselves, whether a public "raw" run really is raw, what processing was applied, or who applied it.** Nothing stops a pipeline when processing states are mixed within one sample. Bergström's survey was manual, covered 42 studies, and inspected metadata and file types, not read content. The auditor makes such a check reproducible and automatic. So far it has been applied to the reads of a few hundred runs and the BAM headers of 10,016 AADR runs, not to the whole archive.

### 3.2 The most defensible contribution

The contribution is a **benchmarked, content-based provenance audit for public aDNA reads**. This section describes the target design; the table at its end says what exists today. It has three parts:

1. **Classifier.** A multi-label verdict (raw, adapter-trimmed, length-floored, collapsed/merged, mapped-only BAM export, deduplicated, MAPQ-filtered, PMD-selected, SRA-Lite quality-stripped), each label with interpretable evidence. Evidence sources:
   - read-length spectrum and hard floors;
   - adapter residue;
   - quality-alphabet cardinality (uniform Q30/Q3 indicates SRA Lite);
   - header grammar (ENA rewritten headers, `M_`/`MT_` collapsed prefixes);
   - duplicate-rate deficits;
   - damage-profile saturation (PMD selection);
   - unmapped-fraction proxies (k-mer containment against the reference);
   - `@PG` lines of the submitted BAM, where available.
2. **Attribution layer.** Separates submitter-side processing from archive-side transformation (ENA generated FASTQ from a submitted BAM; NCBI SRA Lite). To be encoded in PROV-O terms: `wasAttributedTo` submitter vs archive, `wasDerivedFrom` the submitted object.
3. **Pre-eager guard.** Run before nf-core/eager. It refuses, or requires explicit override for, any sample whose libraries mix processing states, such as a mapped-only export alongside a fresh raw download. FracMinHash containment would detect subset relationships, and READ/KIN/NGSCheckMate-style checks would confirm that the libraries come from the same individual.

A fourth piece belongs to GAIA: **FAIR and provenance tags**. Rawness verdicts become machine-actionable FAIR R1.2 provenance tags, packed into Workflow Run RO-Crate. They would also enter the FAIR score as an extra dimension, explicitly *content-verified* rather than metadata-asserted. LLMs help only with descriptive metadata and never override a content verdict.

State on 24 Dec 2026 (component numbers refer to the [implementation map](IMPLEMENTATION_MAP.md)):

| Part | Implemented | Not yet |
|---|---|---|
| Classifier | Levels R0–R4 and 20 tags, from read lengths, adapters, qualities, read names, duplicates, order and damage | k-mer containment; reading `@PG` lines of submitted BAMs (C20) |
| Attribution | Submitter vs archive, as tags | PROV-O / RO-Crate export (C16) |
| Guard | Rules G1–G8, stops nf-core/eager; individuals matched by name (Linker, C21) | FracMinHash containment (C14); identity from genotypes (C17) |
| FAIR and provenance tags | Tags, change log and review list in GAIA; labels compared with the reads (Consistency Auditor, C22) | Dimension in the FAIR score (C13) |

### 3.3 Validation reviewers will expect

1. **A gold standard built from real archives.** Runs where the true processing state is known independently:
   - studies that archived both raw FASTQ and a BAM (Bergström's list is a seed);
   - ENA runs whose *submitted* file is a BAM, compared with the *generated* FASTQ;
   - NCBI runs available in both Normalized and SRA Lite form;
   - authors' statements in the papers.

   Label by hand, report inter-annotator agreement, and freeze the set with a DOI.
2. **A synthetic benchmark with known ground truth.** Take truly raw aDNA runs (shotgun and capture, single- and double-stranded, UDG-treated and untreated) and apply each processing operation under controlled parameters: AdapterRemoval/leeHom/fastp trimming at several `--minlength` values; collapse; bwa aln + MAPQ ≥ 20/25/30 + `samtools view -F4` → bamtofastq; dedup; PMDtools threshold 1/3; SRA Lite quality simplification. Report per-label precision, recall and F1, plus confusion between labels, as functions of depth, read length and damage level.
3. **Specificity on truly raw data. This is the critical one.** Measure the false-positive rate on a large set of verified-raw runs, including modern DNA, short-insert modern libraries and highly degraded aDNA with naturally short fragments. Natural aDNA fragment length can mimic a length floor, and natural damage can mimic PMD selection. Report specificity with confidence intervals, and show that the detector abstains on ambiguous runs rather than guessing (the project already tests this behaviour).
4. **An independent test set.** Studies and labs not used in development, split by time or by BioProject so no study's runs leak between development and test. Ideally include non-human aDNA and ancient metagenomes (AncientMetagenomeDir) to show generalisation.
5. **Evidence of downstream impact.** Show that mixing a mapped-only export with raw reads for the same sample measurably shifts eager outputs: damage estimates, duplication rate, endogenous %, contamination, reference-bias metrics (Günther & Nettelblad 2019; Oliva 2021) and genotype calls. Then show that the guard prevents the shift.
6. **An archive-scale prevalence estimate.** Run the auditor over all ENA/SRA runs linked to aDNA studies (AADR/Poseidon/AncientMetagenomeDir indices) and report the proportion of runs per verdict, broken down by year and by submitter vs archive. This is the headline number.
7. **Ablations and reproducibility.** Contribution of each evidence feature; runtime and cost per run, since streaming only the first N reads has to be justified by convergence curves; containerised and versioned code; an RO-Crate of the benchmark.
8. **If an LLM is involved,** show it does not change content verdicts. Evaluate its explanations or metadata suggestions against curator judgement, following the Ikeda 2025 and Riquelme-García 2025 approach of comparing against a manually curated gold standard.

### 3.4 Making it a community contribution

None of these proposals has been submitted yet.

- **nf-core.** Submit the auditor as an nf-core *module* (one process, container, `meta.yml`, nf-test), plus a small *subworkflow*, for example `fastq_rawness_guard`, that nf-core/eager and nf-core/fetchngs can call. Propose the guard to nf-core/eager as an optional pre-processing check (open a GitHub issue or RFC, and discuss on the nf-core Slack channel #eager).
- **Poseidon / Minotaur.** Propose to the Poseidon team that Minotaur recipes run the auditor before eager, and that the verdict be recorded in the package's sequencing-source file (SSF) or the `.janno` context data. The PMA would then carry content-verified raw-data status.
- **SPAAM / AncientMetagenomeDir.** Propose a library-level column such as `archive_data_state` (raw / processed:<labels> / unknown) with controlled values, validated by AMDirT. This follows the AMDirT precedent of reporting upload errors.
- **MInAS / GSC.** Propose MIxS-aDNA terms for the processing state of the deposited reads and the attribution of any transformation (submitter vs archive). This lines up with Souilmi et al. 2025's call for "amendments to standard metadata formats".
- **ENA / SRA feedback.** ENA already attaches third-party curations to archived records (ENA 2023 NAR update). Submit verdicts as third-party curations, and send a short report to the archives listing runs where generated FASTQ comes from mapped-only BAMs. Recommend that the ENA browser flag this case. For NCBI, recommend that SRA Lite status be shown in run-level metadata.
- **Open data.** Deposit the benchmark, gold-standard labels and archive-wide verdict table on Zenodo with a DOI. Publish RO-Crates for audit runs. Keep the verdict schema in a versioned LinkML/JSON-Schema file that GAIA can import.

---

## 4. Note on GAIA integration (positioning)

GAIA's hybrid design (rules + LLM + ontology + FAIR score) fits the current direction of LLM metadata curation: grounded, template- or schema-constrained, with experts in the loop (SPIRES; Sundaram 2024/2026; Riquelme-García 2025). It adds something those systems lack: **deterministic, content-derived evidence**. In `gaia curate`, metadata and reads share one table, one change log and one review list. That evidence also covers the gap F-UJI-style evaluators acknowledge, namely that automated FAIR checks only test the "surface". The defensible framing is "content-verified provenance as a FAIR reusability signal". Present the LLM components as normalisation and ontology-mapping aids, not as the source of the verdicts.

---

## 5. Search notes

- PubMed queries covered aDNA data sharing/archiving, Poseidon, AADR, AncientMetagenomeDir, the eager/PALEOMIX/aMeta/mag tools, damage tools, relatedness and identity tools, MinHash tools, FAIR evaluators, RO-Crate, and LLM metadata curation from 2023 on. Web searches covered Poseidon/Minotaur, MInAS, SRA Lite, ENA generated files, F-UJI, RO-Crate, PROV-O, FracMinHash and the Orlando primer.
- A targeted PubMed search for studies that audit whether deposited reads are raw or trimmed found nothing. A web search found only forum discussions (Biostars), which supports the claim of novelty. Absence of evidence is not proof; recheck before submission, including bioRxiv and arXiv.

## 6. Items not verified

- **Poseidon final version and DOI.** The eLife reviewed-preprint page (RP98317) and bioRxiv DOI 10.1101/2024.04.12.589180 were seen in web results. I could not confirm a final eLife Version of Record, its DOI (10.7554/eLife.98317 is likely but unconfirmed), or the full author list. It is not in PubMed under the searches tried (repeated on 24 Dec 2026).
- **Minotaur.** I found no standalone paper. It is documented only in the Poseidon preprint and the GitHub repositories (poseidon-framework/minotaur-recipes, minotaur-archive, poseidon-eager). Cite as software.
- **MInAS.** I confirmed only the GSC project page and Zenodo schema releases (v0.6.2 to v0.9.1, still labelled draft). I found no peer-reviewed publication or DOI for a paper. Zenodo DOIs were not individually confirmed.
- **FastQC.** No journal article exists. Cite as software (Andrews S., Babraham Bioinformatics); not verified here.
- **sourmash JOSS papers** (Brown & Irber 2016; sourmash v4, 2024): not verified. Only the F1000Research 2019 paper was checked in PubMed.
- **F-UJI software DOI (Zenodo):** not verified individually. Only the *Patterns* 2021 paper was checked in PubMed.
- **RO-Crate (*Data Science* 2022), Irber et al. 2022 (bioRxiv), and the Orlando 2021 primer:** DOIs seen in web results only, not in PubMed metadata.
- **SRA Lite:** documented only in NCBI web pages and blog posts. I found no peer-reviewed paper describing it.
- **ENA BAM→FASTQ:** confirmed only in ENA documentation and in Bergström 2024. I did not confirm the exact ENA Portal API field name (`submitted_ftp`) or how ENA currently handles unmapped reads in generated FASTQ.
- **Raw-data deposition in *AJHG* 2025:** Souilmi et al. is a reporting and reproducibility standard. I found no separate *AJHG* statement about depositing raw data; the core recommendations are in Bergström 2024 (*Sci Data*).
- **"SPAAM community resources" beyond AncientMetagenomeDir/AMDirT** (for example the SPAAM "Introduction to Ancient Metagenomics" textbook and community guidelines): not verified.
- **Hutton et al. 2026 (arXiv) and Sundaram et al. 2024 (*AMIA*):** PMIDs confirmed, but the PubMed records carry no DOI.
