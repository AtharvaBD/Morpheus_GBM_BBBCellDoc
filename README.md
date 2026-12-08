# Modeling Degradation of Capillary Blood-Brain Barrier and Perivascular Space in Glioblastoma

**Principal Investigator (PI):** Dr. Charu Gupta Kumar  
**First Author:** Atharva Bir Dutta  
**Authors:** Sophia Baltza, Aarohi Bhattacharya

---

## Overview

Glioblastoma multiforme (GBM) is an aggressive primary brain tumor characterized by progressive disruption of the neurovascular microenvironment. This project presents a computational framework for investigating the degradation of the blood-brain barrier (BBB) and perivascular space (PVS) during GBM progression.

The model explores the role of trimethylamine N-oxide (TMAO), a gut microbiome-derived metabolite, as a potential initiator of BBB destabilization. By integrating coupled ordinary differential equations (ODEs) with multicellular tissue-scale simulations, the framework captures interactions among astrocytes, endothelial cells, immune components, and tumor-associated pathways involved in vascular breakdown.

The repository contains simulation models, datasets, figure-generation scripts, manuscript resources, and supporting materials used throughout the study.

---

## Research Objectives

- Investigate the contribution of TMAO-induced oxidative stress to BBB dysfunction.
- Model astrocytic aquaporin-1 (AQP1) and aquaporin-4 (AQP4) dynamics.
- Examine perivascular compression and edema formation during glioblastoma progression.
- Simulate endothelial barrier degradation mediated by extracellular vesicles, inflammatory signaling, and immune remodeling.
- Study the transition from healthy capillary structures to mechanically compromised and highly permeable vascular networks.

---

## Methodology

The computational framework combines:

- Ordinary Differential Equation (ODE)-based biochemical pathway modeling.
- Multicellular tissue simulations of the neurovascular niche.
- Modeling of astrocytes, endothelial cells, immune cells, and glioblastoma-associated factors.
- Analysis of oxidative stress, hypoxia-driven responses, extracellular vesicle signaling, and vascular remodeling.

---

## Repository Structure

```text
.
├── Checkpoints/              # Intermediate simulation checkpoints
├── FigurePPTX/              # Figure source presentations
├── Figures_revised/         # Revised publication figures
│   ├── Figure1_updated/
│   ├── Figure2A_updated/
│   ├── Figure2B_updated/
│   ├── Figure2C_updated/
│   ├── Figure2D_updated/
│   ├── Figure3A_updated/
│   ├── Figure3B_updated/
│   ├── Figure3C_updated/
│   ├── Figure4A_updated/
│   ├── Figure4B_updated/
│   └── Figure5/
├── Finals/                  # Final project deliverables
├── Legacy/                  # Previous versions and archived resources
│   ├── Checkpoints/
│   ├── Outputs/
│   ├── Papers/
│   ├── TiffGenerators/
│   └── Tiffs/
├── ModelData/               # Core model configurations and datasets
│   ├── HealthyModel_56/
│   ├── Astrocyte_36/
│   ├── AstrocyteEdema_76/
│   ├── AstrocyteEdema_77/
│   ├── Astrocyte_dysfunction_45/
│   ├── GBMAfflictedED_63/
│   └── ImmuneModelDesign_115/
├── Paper/                   # Manuscript and reference materials
│   ├── Graphs/
│   └── References/
├── Past/                    # Historical project artifacts
├── Tiffs/                   # TIFF figure outputs
└── Tiff_generator/          # Figure export utilities
```

---

## Key Biological Components

The model incorporates:

- Blood-brain barrier (BBB) integrity
- Perivascular space (PVS) dynamics
- Astrocyte swelling and dysfunction
- Aquaporin polarization and expression
- Reactive oxygen species (ROS) accumulation
- Hypoxia-inducible factor (HIF-1α) signaling
- Tumor-associated macrophage activity
- Extracellular vesicle-mediated communication
- Endothelial tight junction degradation

---

## Technologies

- Morpheus (Multiscale and Multicellular Systems Biology Modeling Platform)
- Python
- Scientific Computing Libraries
- ODE-Based Mathematical Modeling
- Computational Biology Simulations
- Scientific Visualization and Figure Generation

### Primary Software Reference

Starruß J, de Back W, Brusch L, Deutsch A. *Morpheus: a user-friendly modeling environment for multiscale and multicellular systems biology.* Bioinformatics. 2014;30(9):1331-1332.

---

## Acknowledgments

This work was conducted under the supervision of **Dr. Charu Gupta Kumar**. The authors acknowledge contributions from all team members toward model development, simulation design, figure preparation, and manuscript development.

---

## License

This repository is provided for research and academic purposes. Please refer to the license file for usage terms.
