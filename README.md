# PhD Work 2026–2027

**Thesis:** Modelling the Impact of Environmental Factors on Intentions Towards Sustainable Wooden Furniture: Application of the Theory of Planned Behavior
**Researcher:** Richa Grover · **Supervisor:** Dr. Ruchi Jain Garg · Sharda School of Business Studies, Sharda University

## Contents

| Path | Description |
|---|---|
| `presentation/Richa_Grover_DRC_Presentation_v2.pptx` | DRC presentation. Chapter 4 tables are set up with the study's constructs and hypotheses; result cells are left blank for the actual analysis. |
| `presentation/PRACTICE_Richa_Grover_DRC_Simulated_Results.pptx` | **Practice copy only.** Results slides filled from simulated data and labelled on every slide. |
| `data/Richa_Grover_Survey_Database_384.xlsx` | Empty data-entry database for 384 respondents, with codebook, validation and auto-updating summary. |
| `data/PRACTICE_Simulated_Survey_Data_384.xlsx` | **Simulated data for rehearsal.** 384 computer-generated responses, not survey results. |
| `papers/CADE2027_Grover_Full_Paper_Draft.docx` | Full paper draft for CADE 2027. |
| `papers/Embracing_Open_Standards_Pathway_to_Innovation_and_Secure_Digital_Transformation.docx` | Paper: Embracing Open Standards – Pathway to Innovation and Secure Digital Transformation. |
| `resources/README.md` | Reference reports and sources, with summaries and links (e.g., GlobeScan Healthy & Sustainable Living Report 2026). |
| `analysis/analyse_survey_pls.py` | PLS-SEM analysis script (loadings, α, CR, AVE, VIF, HTMT, Fornell–Larcker, bootstrapped paths, R², f², mediation). |

## Important

Files marked **PRACTICE** contain simulated data generated for rehearsal. They are not study findings and must not be reported as results.

## Running the analysis

```bash
pip install numpy pandas scipy openpyxl
python analysis/analyse_survey_pls.py data/Richa_Grover_Survey_Database_384.xlsx results.json
```
Only rows with all 21 Likert items answered are analysed. Confirm final figures in SmartPLS before reporting.
