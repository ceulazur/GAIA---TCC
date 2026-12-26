# Second annotation of the tissue reference

The tissue reference (60 AADR strings mapped to Uberon) was made by one annotator, so its error is unknown. **The second annotation has not been done yet.** It needs a person with knowledge of skeletal anatomy or ancient DNA sampling. A language model does not count as the second annotator.

1. Copy `sheet_blank.tsv` and open it in a spreadsheet. Do not open `reeval_2026-12/data_e1/tissue_map_reconstructed.csv` or any GAIA output first.
2. For each string, search [Uberon in the EBI Ontology Lookup Service](https://www.ebi.ac.uk/ols4/ontologies/uberon) and enter the ID (`UBERON:0001694`) and label of the **most specific term that the text supports**.
   - The strings say what was sampled from an ancient human skeleton. "petrous (cochlea)" is a sample drilled from the petrous bone.
   - When the text names an element and a part of it, choose the one that was sampled.
   - If no term fits, leave the ID empty and say why in the comment.
3. Mark whether you are certain. Do not discuss the strings with the first annotator before scoring.
4. Score it:

   ```bash
   python3 experiments/crosscheck_2026-12/code/agreement.py score filled.tsv uberon-basic.obo
   ```

The script prints the share of equal terms, Cohen's kappa and every disagreement, graded by the Uberon hierarchy. Settle the disagreements together, record both original answers, and rescore the tissue results with the agreed reference.
