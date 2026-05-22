# GeneRx — Personalized Medicine Recommendation System
### Built by Rihana Shaik | B.Tech CSE, Mohan Babu University

---

## What This Project Does

GeneRx is a **pharmacogenomics-based treatment recommendation engine**.
It takes a patient's:
- Clinical condition (e.g. Breast Cancer, Depression, Cardiovascular Disease)
- Genomic variants (e.g. CYP2D6 *4/*4, BRCA1 Pathogenic Variant)

And returns:
- A ranked list of drug recommendations with compatibility scores (0–100)
- Gene-drug interaction warnings based on CPIC guidelines
- Patient-specific dosing advice

---

## Technologies Used

| Layer       | Tech                              |
|-------------|-----------------------------------|
| Backend     | Python 3.10+, Flask               |
| Knowledge   | CPIC Guidelines, PharmGKB         |
| Frontend    | HTML5, CSS3, Vanilla JavaScript   |
| Fonts       | Google Fonts (Syne, DM Sans)      |

---

## How to Run Locally

```bash
# 1. Clone or download this project
cd genomed

# 2. Create a virtual environment
python -m venv venv
source venv/bin/activate        # Windows: venv\Scripts\activate

# 3. Install dependencies
pip install -r requirements.txt

# 4. Run the app
python app.py
```

Then open your browser at: **http://localhost:5000**

---

## Project Structure

```
genomed/
├── app.py               ← Main backend (Flask + pharmacogenomics engine)
├── requirements.txt     ← Python dependencies
├── README.md
└── templates/
    └── index.html       ← Frontend UI
```

---

## Genes Covered

| Gene      | Role                                          | Conditions               |
|-----------|-----------------------------------------------|--------------------------|
| CYP2D6    | Metabolizes ~25% of all drugs                 | Pain, Depression, Cancer |
| CYP2C19   | Antiplatelet, PPIs, antidepressants           | CVD, GERD, Depression    |
| BRCA1     | DNA repair — cancer predisposition            | Breast Cancer            |
| HER2      | Growth factor receptor                        | Breast Cancer            |
| TPMT      | Thiopurine methyltransferase                  | Leukemia, IBD            |

---

## Example Use Case

**Patient:** 52-year-old Female, Breast Cancer
**Genes:** BRCA1 = Pathogenic Variant, HER2 = Amplified (3+)

**GeneRx Output:**
- ✅ Trastuzumab — Score 95 — TOP PICK (HER2 amplified → first-line)
- ✅ PARP Inhibitors — Score 88 — Recommended (BRCA1 → synthetic lethality)
- ⚠ Chemotherapy — Score 65 — Use with Caution

---

## Future Enhancements

- [ ] Upload real VCF (genomic variant call) files
- [ ] Integrate ClinVar API for real-time variant lookup
- [ ] Add ML model trained on PharmGKB dataset
- [ ] PDF report generation per patient
- [ ] User authentication (doctor/patient roles)

---

## Domain Keywords (for Resume/GitHub)

`Pharmacogenomics` `Genomic Data Analysis` `Precision Medicine`
`Python Flask` `CPIC Guidelines` `Drug-Gene Interactions`
`Bioinformatics` `Healthcare AI` `REST API`

---

*This project is for educational purposes. Always consult a licensed healthcare
professional for actual medical decisions.*
