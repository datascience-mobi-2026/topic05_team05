# Team Pancreatic Adenocarcinoma 

## 📝 Syntax for Data commits (summaries)
In order to obtain a clear history we use the following standardised format:
**Type(scope/sub-scope): Description (english imperative)**

* **feature(data-analysis):** For modified code.
* **feature(data-analysis/snv):** For modified sub-fields or tests.
* **feature(data-analysis/snv/k-means):** For modified sub-fields or tests.
* **docs(proposal):** For everything related to the text/PDF.

## 🛠 Source Code Correction
* **fix(scope): Short description of the fixed error**

## 🌿 Our Structure
- Please use the respective branches (feature/...)!
- The `main` branch is only used for final versions.

## 🗺 Project Roadmap & Branch Logic
```mermaid
graph TD
    Main[main branch] --- Docs[docs/literature-and-proposal]
    Main --- Data[feature/statistical-analysis]
    Data --- SNV[feature/data-analysis/snv]
    Main --- Oncoprint[feature/oncoprint]
    Main --- Fix[fix/bug-identifier]
    Main --- Cleaning[feature/data-cleaning]

