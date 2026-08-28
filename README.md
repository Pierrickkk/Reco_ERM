# Reco_ERM

This repository contains the **MRI reconstruction and data processing code** developed for the sequences used in the MRE (Magnetic Resonance Elastography) project.

All reconstruction and processing code in this repository was developed in **Julia**.

## Related repositories

The sequences used to acquire the data are developed in:

https://github.com/Pierrickkk/Bruker_pulseq_sequence

The corresponding **Pulseq–Bruker interpreter**, used to run Pulseq sequences on Bruker/ParaVision systems, is developed in:

https://github.com/PreclinicalPulseq/bruker_pulseq_private.git

The three repositories are therefore complementary:

- **Pulseq–Bruker interpreter** → interprets and executes Pulseq sequences on Bruker systems
- **Bruker_pulseq_sequence** → contains the Pulseq sequences and their development/testing
- **Reco_ERM** → contains the reconstruction and processing of the acquired data

## Repository content

This repository includes:

- MRI reconstruction pipelines
- Reconstruction of RARE / RARE-MRE acquisitions
- MRE data processing
- Phase and magnitude image processing
- Experimental and validation scripts
- Julia utilities developed for the project

## Development

The reconstruction code was developed during **2026** alongside the development and validation of the Pulseq–Bruker sequences.

The latest RARE-MRE sequence used for the reconstruction workflow is:

`cleaned_rare_mre_pb`

This sequence is available in the `Bruker_pulseq_sequence` repository.

## Language

All code in this repository is written in **Julia**.
