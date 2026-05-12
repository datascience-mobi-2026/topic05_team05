# Team Pancreatic Adenocarcinoma 

## Gist
In order to exchange small code fragments we use Gist
<script src="https://gist.github.com/Trisco05/fc2155aa1a21b6ab1b5b51e082998258.js"></script>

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

## 📋 Task Management & Workflow
We use **GitHub Issues** to organize our collaboration. We operate based on defined roles where tasks are dynamically allocated and tracked.

*   **Role-Based Responsibility:** Tasks are created as Issues and assigned to the person responsible for the certain area
*   **Tracking:** Each team member is responsible for checking off their individuel tasks up on conpletion.


## 🗺 Project Roadmap & Branch Logic
```mermaid
graph TD
    Main[main branch] --- Docs[docs/literature-and-proposal]
    Main --- Data[feature/statistical-analysis]
    Main --- Oncoprint[feature/oncoprint]
    Data --- Fix[fix/bug-identifier]
    Main --- Cleaning[feature/data-cleaning]
    Data --- 1[Sub branch 1: Mutation Landscape]
    Data --- 2[Sub branch 2: Copy Number Aberrations]
    Data --- 3[Sub branch 3: Unsupervised Subtyping]
    Data --- 4[Sub branch 4: DNA-RNA Integration]
    Data --- 5[Sub branch 5:Advanced Multi-Omics]
