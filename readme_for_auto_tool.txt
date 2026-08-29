GMrepo Keyword Mapping Tool
Version: 1.0.0
Author: Yongmei Bai
Date: July 2026
Python: 3.12+

Overview
GMrepo Keyword Mapping Tool is a Flask-based web application that automatically maps Keywords Plus from scientific publications to GMrepo phenotypes (MeSH IDs) and NCBI Taxonomy IDs, generating corresponding GMrepo links for seamless database validation.

Key Features:

Upload Excel files containing DOI and Keywords Plus

Match phenotypes using MeSH vocabulary and taxonomy using NCBI Taxonomy database

Generate GMrepo deep links automatically

Export results in Excel, CSV, HTML, and JSON formats

Produce interactive HTML visualization reports

Quick Start
1. Install Dependencies
bash
pip install flask flask-cors pandas openpyxl rapidfuzz
If you prefer not to install rapidfuzz, the tool will fall back to Python's built-in difflib:

bash
pip install flask flask-cors pandas openpyxl
2. Prepare Mapping Data
Place the following two mapping files in the templates/ directory:

File	Required Columns
GMrepo_phenotype.xlsx	phenotype_name, MeSHid
ncbi_taxonomy_id_mapping.xlsx	scientific_name, ncbi_taxon_id
3. Start the Server
bash
python app.py
Access the tool at: http://localhost:5000

Input File Format
Uploaded Excel files must contain the following two columns:

Column	Description	Example
DOI	Digital Object Identifier of the publication	10.1007/s00281-025-01036-x
Keywords Plus	Keywords separated by semicolons (;)	CHAIN FATTY-ACIDS; LACTOBACILLUS
Supported formats: .xlsx, .xls
File size limit: 50MB