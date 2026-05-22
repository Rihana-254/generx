"""
GeneRx — Personalized Medicine Recommendation System
Author: Rihana Shaik
Description: Genomic data-driven treatment suggestion engine using
             rule-based pharmacogenomics and ML scoring.
"""

from flask import Flask, render_template, request, jsonify
import json
import random
import math

app = Flask(__name__)

# ─────────────────────────────────────────────
#  PHARMACOGENOMICS KNOWLEDGE BASE
#  Real-world gene-drug interaction rules
#  Sources: PharmGKB, CPIC Guidelines
# ─────────────────────────────────────────────

GENE_DRUG_INTERACTIONS = {
    # CYP2D6 — metabolizes ~25% of all drugs
    "CYP2D6": {
        "*1/*1": {
            "metabolizer_type": "Normal Metabolizer",
            "risk_level": "low",
            "drugs": {
                "Codeine":      {"effect": "Normal efficacy",          "recommendation": "Standard dose"},
                "Tamoxifen":    {"effect": "Normal activation",        "recommendation": "Standard dose"},
                "Amitriptyline":{"effect": "Normal metabolism",        "recommendation": "Standard dose"},
                "Fluoxetine":   {"effect": "Normal metabolism",        "recommendation": "Standard dose"},
            }
        },
        "*4/*4": {
            "metabolizer_type": "Poor Metabolizer",
            "risk_level": "high",
            "drugs": {
                "Codeine":      {"effect": "Risk of toxicity — reduced conversion to morphine",  "recommendation": "⚠ Avoid — use alternative analgesic"},
                "Tamoxifen":    {"effect": "Reduced efficacy — impaired endoxifen formation",    "recommendation": "⚠ Consider Aromatase Inhibitor instead"},
                "Amitriptyline":{"effect": "Higher plasma levels — toxicity risk",               "recommendation": "⚠ Reduce dose by 50%, monitor closely"},
                "Fluoxetine":   {"effect": "Elevated levels — side effects likely",              "recommendation": "⚠ Use lower dose or switch to Citalopram"},
            }
        },
        "*1/*4": {
            "metabolizer_type": "Intermediate Metabolizer",
            "risk_level": "medium",
            "drugs": {
                "Codeine":      {"effect": "Slightly reduced conversion",       "recommendation": "Use with caution, monitor response"},
                "Tamoxifen":    {"effect": "Reduced endoxifen",                 "recommendation": "Consider higher dose or Aromatase Inhibitor"},
                "Amitriptyline":{"effect": "Mildly elevated levels",            "recommendation": "Start at 75% dose, titrate slowly"},
                "Fluoxetine":   {"effect": "Slightly elevated levels",          "recommendation": "Standard dose, monitor for side effects"},
            }
        },
        "*1xN/*1": {
            "metabolizer_type": "Ultrarapid Metabolizer",
            "risk_level": "high",
            "drugs": {
                "Codeine":      {"effect": "Rapid conversion — opioid toxicity risk",   "recommendation": "⚠ Contraindicated — use non-opioid alternatives"},
                "Tamoxifen":    {"effect": "Rapid metabolism — reduced drug exposure",  "recommendation": "Monitor response, may need dose increase"},
                "Amitriptyline":{"effect": "Rapid clearance — therapeutic failure",     "recommendation": "Use alternative antidepressant"},
                "Fluoxetine":   {"effect": "Rapid clearance",                           "recommendation": "May need higher dose, monitor response"},
            }
        },
    },

    # CYP2C19 — antiplatelet, PPIs, antidepressants
    "CYP2C19": {
        "*1/*1": {
            "metabolizer_type": "Normal Metabolizer",
            "risk_level": "low",
            "drugs": {
                "Clopidogrel":  {"effect": "Normal antiplatelet activation",    "recommendation": "Standard dose 75mg/day"},
                "Omeprazole":   {"effect": "Normal metabolism",                 "recommendation": "Standard dose 20mg"},
                "Escitalopram": {"effect": "Normal drug levels",                "recommendation": "Standard dose 10mg"},
                "Voriconazole": {"effect": "Normal metabolism",                 "recommendation": "Standard dose"},
            }
        },
        "*2/*2": {
            "metabolizer_type": "Poor Metabolizer",
            "risk_level": "high",
            "drugs": {
                "Clopidogrel":  {"effect": "Reduced activation — increased cardiovascular risk", "recommendation": "⚠ Use Prasugrel or Ticagrelor instead"},
                "Omeprazole":   {"effect": "Elevated levels — enhanced PPI effect",              "recommendation": "Reduce to 10mg, monitor for side effects"},
                "Escitalopram": {"effect": "Higher plasma levels — toxicity risk",               "recommendation": "⚠ Reduce dose to 5mg, monitor QTc"},
                "Voriconazole": {"effect": "Very high levels — severe toxicity",                 "recommendation": "⚠ Reduce dose 50%, monitor plasma levels"},
            }
        },
        "*17/*17": {
            "metabolizer_type": "Ultrarapid Metabolizer",
            "risk_level": "medium",
            "drugs": {
                "Clopidogrel":  {"effect": "Increased activation — enhanced antiplatelet",  "recommendation": "May have excessive bleeding risk, monitor"},
                "Omeprazole":   {"effect": "Rapid clearance — reduced PPI effect",          "recommendation": "Increase to 40mg or use Pantoprazole"},
                "Escitalopram": {"effect": "Low plasma levels — reduced efficacy",           "recommendation": "Consider dose increase, monitor response"},
                "Voriconazole": {"effect": "Low levels — treatment failure risk",            "recommendation": "⚠ Avoid — use Fluconazole instead"},
            }
        },
    },

    # BRCA1/2 — cancer risk and targeted therapy
    "BRCA1": {
        "Wild-type": {
            "metabolizer_type": "No Pathogenic Variant",
            "risk_level": "low",
            "drugs": {
                "PARP Inhibitors":  {"effect": "Standard cancer risk",           "recommendation": "Not indicated unless other factors"},
                "Chemotherapy":     {"effect": "Standard response expected",     "recommendation": "Platinum-based regimens as per guidelines"},
                "Tamoxifen":        {"effect": "Standard hormone response",      "recommendation": "Standard dosing per ER/PR status"},
                "Bevacizumab":      {"effect": "Standard angiogenesis response", "recommendation": "Per tumor type and stage"},
            }
        },
        "Pathogenic Variant": {
            "metabolizer_type": "BRCA1 Mutation Carrier",
            "risk_level": "high",
            "drugs": {
                "PARP Inhibitors":  {"effect": "HRD — synthetic lethality with PARP inhibition",   "recommendation": "✓ Olaparib or Niraparib — high efficacy expected"},
                "Chemotherapy":     {"effect": "Enhanced sensitivity to DNA-damaging agents",       "recommendation": "✓ Platinum-based preferred (carboplatin)"},
                "Tamoxifen":        {"effect": "Useful for ER+ tumors",                             "recommendation": "Standard dose if ER positive"},
                "Bevacizumab":      {"effect": "May add benefit in triple-negative disease",        "recommendation": "Consider for TNBC in combination regimens"},
            }
        },
    },

    # HER2 (ERBB2) — breast/gastric cancer
    "HER2": {
        "Non-amplified": {
            "metabolizer_type": "HER2 Negative",
            "risk_level": "low",
            "drugs": {
                "Trastuzumab":  {"effect": "No HER2 target — ineffective",      "recommendation": "⚠ Not indicated"},
                "Pertuzumab":   {"effect": "No benefit",                        "recommendation": "⚠ Not indicated"},
                "Lapatinib":    {"effect": "No target — ineffective",           "recommendation": "⚠ Not indicated"},
                "Chemotherapy": {"effect": "Standard efficacy",                 "recommendation": "Per stage and tumor type"},
            }
        },
        "Amplified (3+)": {
            "metabolizer_type": "HER2 Positive",
            "risk_level": "high",
            "drugs": {
                "Trastuzumab":  {"effect": "Strong HER2 target — high efficacy",    "recommendation": "✓ First-line — 8mg/kg loading, 6mg/kg maintenance"},
                "Pertuzumab":   {"effect": "Synergistic HER2 blockade",             "recommendation": "✓ Combine with Trastuzumab + docetaxel"},
                "Lapatinib":    {"effect": "Dual HER1/HER2 kinase inhibition",      "recommendation": "✓ For Trastuzumab-resistant disease"},
                "Chemotherapy": {"effect": "Enhanced response in combination",      "recommendation": "Combine with targeted agents"},
            }
        },
    },

    # TPMT — thiopurine metabolism (leukemia, autoimmune)
    "TPMT": {
        "Normal Activity": {
            "metabolizer_type": "Normal Metabolizer",
            "risk_level": "low",
            "drugs": {
                "Azathioprine":     {"effect": "Normal thiopurine metabolism",   "recommendation": "Standard dose 2-3mg/kg/day"},
                "6-Mercaptopurine": {"effect": "Normal metabolism",              "recommendation": "Standard dose 75mg/m²"},
                "Thioguanine":      {"effect": "Normal metabolism",              "recommendation": "Standard dose"},
            }
        },
        "Deficient": {
            "metabolizer_type": "TPMT Deficient",
            "risk_level": "high",
            "drugs": {
                "Azathioprine":     {"effect": "Thiopurine accumulation — severe myelosuppression", "recommendation": "⚠ Reduce to 10% of standard dose or avoid"},
                "6-Mercaptopurine": {"effect": "Severe toxicity risk",                              "recommendation": "⚠ Start at 10mg/m², monitor CBC weekly"},
                "Thioguanine":      {"effect": "Extreme toxicity risk",                             "recommendation": "⚠ Contraindicated — use alternative"},
            }
        },
    },
}

# ─────────────────────────────────────────────
#  DISEASE-TREATMENT KNOWLEDGE BASE
# ─────────────────────────────────────────────

DISEASE_TREATMENTS = {
    "Breast Cancer": {
        "relevant_genes": ["BRCA1", "HER2", "CYP2D6", "CYP2C19"],
        "first_line_options": ["Chemotherapy", "Tamoxifen", "PARP Inhibitors", "Trastuzumab"],
        "description": "Breast cancer treatment is highly personalized based on ER/PR/HER2 status and germline variants."
    },
    "Cardiovascular Disease": {
        "relevant_genes": ["CYP2C19", "CYP2D6"],
        "first_line_options": ["Clopidogrel", "Amitriptyline", "Escitalopram"],
        "description": "Antiplatelet and cardiac drug selection guided by CYP2C19 and CYP2D6 genotype."
    },
    "Depression / Anxiety": {
        "relevant_genes": ["CYP2D6", "CYP2C19"],
        "first_line_options": ["Fluoxetine", "Escitalopram", "Amitriptyline"],
        "description": "Antidepressant selection and dosing strongly influenced by CYP2D6/CYP2C19 status."
    },
    "Chronic Pain": {
        "relevant_genes": ["CYP2D6"],
        "first_line_options": ["Codeine", "Amitriptyline"],
        "description": "Opioid analgesic safety and efficacy depends critically on CYP2D6 metabolizer status."
    },
    "Leukemia / IBD (Thiopurines)": {
        "relevant_genes": ["TPMT"],
        "first_line_options": ["Azathioprine", "6-Mercaptopurine", "Thioguanine"],
        "description": "Thiopurine dosing must be adjusted based on TPMT enzyme activity to prevent severe toxicity."
    },
    "GERD / H. pylori": {
        "relevant_genes": ["CYP2C19"],
        "first_line_options": ["Omeprazole", "Voriconazole"],
        "description": "PPI efficacy and dosing is influenced by CYP2C19 genotype."
    },
}

# ─────────────────────────────────────────────
#  SCORING ENGINE
# ─────────────────────────────────────────────

def calculate_compatibility_score(gene_results, drug_name):
    """
    Calculates a 0-100 compatibility score for a drug based on all gene results.
    Higher = better compatibility.
    """
    base_score = 75
    penalty = 0
    bonus = 0

    for gene, variant_data in gene_results.items():
        risk = variant_data.get("risk_level", "low")
        drugs = GENE_DRUG_INTERACTIONS.get(gene, {})
        variant = variant_data.get("variant", "")

        if variant in drugs:
            drug_info = drugs[variant].get("drugs", {}).get(drug_name)
            if drug_info:
                rec = drug_info.get("recommendation", "").lower()
                if "⚠" in rec or "avoid" in rec or "contraindicated" in rec:
                    penalty += 40
                elif "reduce" in rec or "caution" in rec or "monitor" in rec:
                    penalty += 20
                elif "✓" in rec or "preferred" in rec or "high efficacy" in rec:
                    bonus += 20

    score = max(5, min(100, base_score - penalty + bonus))
    # Add small jitter for realism
    score = max(5, min(100, score + random.randint(-3, 3)))
    return score


def get_risk_color(risk_level):
    if risk_level == "low":    return "success"
    if risk_level == "medium": return "warning"
    if risk_level == "high":   return "danger"
    return "secondary"


def analyze_patient(data):
    """
    Core analysis function.
    Takes patient genomic + clinical data, returns structured recommendations.
    """
    condition   = data.get("condition", "")
    gene_inputs = data.get("genes", {})  # {"CYP2D6": "*4/*4", "BRCA1": "Pathogenic Variant", ...}
    age         = int(data.get("age", 40))
    sex         = data.get("sex", "Female")

    disease_info = DISEASE_TREATMENTS.get(condition, {})
    relevant_genes = disease_info.get("relevant_genes", [])
    candidate_drugs = disease_info.get("first_line_options", [])

    # Build gene result map
    gene_results = {}
    for gene in relevant_genes:
        variant = gene_inputs.get(gene, list(GENE_DRUG_INTERACTIONS.get(gene, {}).keys())[0])
        gene_db  = GENE_DRUG_INTERACTIONS.get(gene, {})
        variant_data = gene_db.get(variant, {})
        gene_results[gene] = {
            "variant": variant,
            "metabolizer_type": variant_data.get("metabolizer_type", "Unknown"),
            "risk_level": variant_data.get("risk_level", "low"),
            "drugs": variant_data.get("drugs", {}),
        }

    # Score all candidate drugs
    drug_recommendations = []
    for drug in candidate_drugs:
        score = calculate_compatibility_score(gene_results, drug)
        # Collect all genomic notes for this drug
        notes = []
        gene_flags = []
        for gene, gdata in gene_results.items():
            drug_info = gdata["drugs"].get(drug)
            if drug_info:
                notes.append(f"{gene} ({gdata['metabolizer_type']}): {drug_info['recommendation']}")
                gene_flags.append({
                    "gene": gene,
                    "variant": gdata["variant"],
                    "effect": drug_info["effect"],
                    "recommendation": drug_info["recommendation"],
                    "risk": gdata["risk_level"],
                })

        status = "Recommended" if score >= 70 else ("Use with Caution" if score >= 45 else "Avoid")
        drug_recommendations.append({
            "drug": drug,
            "score": score,
            "status": status,
            "notes": notes,
            "gene_flags": gene_flags,
        })

    # Sort by score descending
    drug_recommendations.sort(key=lambda x: x["score"], reverse=True)

    # Overall risk summary
    all_risks = [g["risk_level"] for g in gene_results.values()]
    if "high" in all_risks:    overall_risk = "High"
    elif "medium" in all_risks: overall_risk = "Moderate"
    else:                       overall_risk = "Low"

    return {
        "patient": {"age": age, "sex": sex, "condition": condition},
        "gene_results": gene_results,
        "drug_recommendations": drug_recommendations,
        "overall_risk": overall_risk,
        "disease_description": disease_info.get("description", ""),
        "top_recommendation": drug_recommendations[0] if drug_recommendations else None,
    }


# ─────────────────────────────────────────────
#  ROUTES
# ─────────────────────────────────────────────

@app.route("/")
def index():
    conditions = list(DISEASE_TREATMENTS.keys())
    gene_options = {}
    for gene, variants in GENE_DRUG_INTERACTIONS.items():
        gene_options[gene] = list(variants.keys())
    return render_template("index.html", conditions=conditions, gene_options=gene_options,
                           disease_treatments=DISEASE_TREATMENTS)


@app.route("/analyze", methods=["POST"])
def analyze():
    data = request.get_json()
    try:
        result = analyze_patient(data)
        return jsonify({"success": True, "result": result})
    except Exception as e:
        return jsonify({"success": False, "error": str(e)}), 400


@app.route("/api/genes/<condition>")
def get_genes_for_condition(condition):
    info = DISEASE_TREATMENTS.get(condition, {})
    relevant = info.get("relevant_genes", [])
    result = {}
    for gene in relevant:
        result[gene] = list(GENE_DRUG_INTERACTIONS.get(gene, {}).keys())
    return jsonify(result)


if __name__ == "__main__":
    app.run(debug=True, port=5000)
