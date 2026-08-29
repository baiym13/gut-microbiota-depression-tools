import os
import uuid
import pandas as pd
import numpy as np
from flask import Flask, render_template, request, jsonify, send_file
from flask_cors import CORS
from werkzeug.utils import secure_filename
from datetime import datetime
import re
import json
import warnings
warnings.filterwarnings('ignore')

try:
    from rapidfuzz import fuzz, process
    USE_RAPIDFUZZ = True
    print("✅ Using rapidfuzz for fuzzy matching")
except ImportError:
    USE_RAPIDFUZZ = False
    print("⚠️ rapidfuzz not installed, using difflib")
    from difflib import get_close_matches, SequenceMatcher

app = Flask(__name__)
CORS(app)

app.config['UPLOAD_FOLDER'] = 'uploads'
app.config['DOWNLOAD_FOLDER'] = 'downloads'
app.config['MAX_CONTENT_LENGTH'] = 50 * 1024 * 1024
app.config['ALLOWED_EXTENSIONS'] = {'xlsx', 'xls'}

os.makedirs(app.config['UPLOAD_FOLDER'], exist_ok=True)
os.makedirs(app.config['DOWNLOAD_FOLDER'], exist_ok=True)
os.makedirs('templates', exist_ok=True)

MESH_DF = None
NCBI_DF = None
SIMILARITY_THRESHOLD = 60

def safe_str(value):
    if pd.isna(value):
        return ''
    if isinstance(value, (datetime, pd.Timestamp)):
        return value.strftime('%Y-%m-%d')
    if isinstance(value, (int, float)):
        return str(int(value) if value == int(value) else value)
    if isinstance(value, bool):
        return str(value).lower()
    return str(value)

def normalize_text(text):
    if not text:
        return ''
    text = safe_str(text).lower()
    text = text.replace('-', ' ').replace('_', ' ').replace('/', ' ')
    text = text.replace("'", '').replace('"', '')
    text = re.sub(r'[^a-z0-9\s]', '', text)
    text = re.sub(r'\s+', ' ', text).strip()
    return text

def load_mapping_files():
    global MESH_DF, NCBI_DF
    
    mesh_path = os.path.join('templates', 'GMrepo_phenotype.xlsx')
    ncbi_path = os.path.join('templates', 'ncbi_taxonomy_id_mapping.xlsx')
    
    print("=" * 60)
    print("Loading mapping files...")
    print("=" * 60)
    
    try:
        if os.path.exists(mesh_path):
            MESH_DF = pd.read_excel(mesh_path, dtype=str)
            print(f"✅ Loaded phenotype mapping: {len(MESH_DF)} records")
        else:
            print(f"⚠️ Phenotype mapping file not found, creating sample data")
            MESH_DF = pd.DataFrame({
                'phenotype_name': [
                    'Alzheimer Disease', 'Crohn Disease', 'Ulcerative Colitis',
                    'Irritable Bowel Syndrome', 'Major Depressive Disorder',
                    'Parkinson Disease', 'Type 2 Diabetes', 'Obesity',
                    'Inflammatory Bowel Disease', 'Colitis', 'Depression',
                    'Colorectal Cancer', 'Anxiety', 'Bipolar Disorder'
                ],
                'MeSHid': [
                    'D000544', 'D003424', 'D003093', 'D019150', 'D003865',
                    'D010300', 'D003924', 'D009765', 'D015212', 'D003093', 'D003865',
                    'D003110', 'D001008', 'D001714'
                ]
            })
            MESH_DF.to_excel(mesh_path, index=False)
            print(f"✅ Created sample phenotype mapping: {mesh_path}")
    except Exception as e:
        print(f"❌ Failed to load phenotype mapping: {e}")
        MESH_DF = pd.DataFrame({'phenotype_name': [], 'MeSHid': []})
    
    try:
        if os.path.exists(ncbi_path):
            NCBI_DF = pd.read_excel(ncbi_path, dtype=str)
            print(f"✅ Loaded NCBI Taxonomy mapping: {len(NCBI_DF)} records")
        else:
            print(f"⚠️ NCBI Taxonomy mapping file not found, creating sample data")
            NCBI_DF = pd.DataFrame({
                'scientific_name': [
                    'Escherichia coli', 'Bacteroides fragilis', 'Lactobacillus acidophilus',
                    'Bifidobacterium longum', 'Clostridium difficile', 
                    'Faecalibacterium prausnitzii', 'Lactobacillus helveticus',
                    'Akkermansia muciniphila', 'Bacteroides thetaiotaomicron'
                ],
                'ncbi_taxon_id': ['562', '817', '1579', '216816', '1496', '853', '1582', '239935', '818']
            })
            NCBI_DF.to_excel(ncbi_path, index=False)
            print(f"✅ Created sample NCBI mapping: {ncbi_path}")
    except Exception as e:
        print(f"❌ Failed to load NCBI mapping: {e}")
        NCBI_DF = pd.DataFrame({'scientific_name': [], 'ncbi_taxon_id': []})
    
    if MESH_DF is not None and len(MESH_DF) > 0:
        MESH_DF['phenotype_name'] = MESH_DF['phenotype_name'].apply(lambda x: safe_str(x) if pd.notna(x) else '')
        MESH_DF['MeSHid'] = MESH_DF['MeSHid'].apply(lambda x: safe_str(x) if pd.notna(x) else '')
        MESH_DF = MESH_DF[(MESH_DF['phenotype_name'] != '') & (MESH_DF['MeSHid'] != '')]
        MESH_DF['phenotype_norm'] = MESH_DF['phenotype_name'].apply(lambda x: normalize_text(x) if x else '')
        print(f"✅ Cleaned phenotype records: {len(MESH_DF)}")
    
    if NCBI_DF is not None and len(NCBI_DF) > 0:
        NCBI_DF['scientific_name'] = NCBI_DF['scientific_name'].apply(lambda x: safe_str(x) if pd.notna(x) else '')
        NCBI_DF['ncbi_taxon_id'] = NCBI_DF['ncbi_taxon_id'].apply(lambda x: safe_str(x) if pd.notna(x) else '')
        NCBI_DF = NCBI_DF[(NCBI_DF['scientific_name'] != '') & (NCBI_DF['ncbi_taxon_id'] != '')]
        NCBI_DF['name_norm'] = NCBI_DF['scientific_name'].apply(lambda x: normalize_text(x) if x else '')
        print(f"✅ Cleaned NCBI records: {len(NCBI_DF)}")

def find_best_match(query, candidates, original_list, threshold=60):
    if not query or not candidates:
        return None, None, 0, False
    
    query_norm = normalize_text(query)
    if not query_norm:
        return None, None, 0, False
    
    if isinstance(candidates, pd.Series):
        candidates = candidates.tolist()
    
    all_scores = []
    
    if USE_RAPIDFUZZ:
        results = process.extract(
            query_norm,
            candidates,
            scorer=fuzz.token_sort_ratio,
            limit=len(candidates)
        )
        for matched_norm, score, idx in results:
            original = original_list[idx] if idx < len(original_list) else None
            all_scores.append({
                'matched_norm': matched_norm,
                'original': original,
                'score': score,
                'idx': idx
            })
    else:
        from difflib import SequenceMatcher
        for idx, cand in enumerate(candidates):
            score = SequenceMatcher(None, query_norm, cand).ratio() * 100
            original = original_list[idx] if idx < len(original_list) else None
            all_scores.append({
                'matched_norm': cand,
                'original': original,
                'score': score,
                'idx': idx
            })
    
    all_scores.sort(key=lambda x: x['score'], reverse=True)
    
    if all_scores:
        best = all_scores[0]
        is_valid = best['score'] >= threshold
        return best['matched_norm'], best['original'], best['score'], is_valid
    
    return None, None, 0, False

def match_keyword_to_mesh(keyword):
    if not keyword:
        return None, None, 0
    
    keyword_norm = normalize_text(keyword)
    
    for i, name in enumerate(MESH_DF['phenotype_name']):
        if normalize_text(name) == keyword_norm:
            return MESH_DF['MeSHid'].iloc[i], name, 100
    
    matched_norm, original, score, is_valid = find_best_match(
        keyword, MESH_DF['phenotype_norm'].tolist(),
        MESH_DF['phenotype_name'].tolist(), threshold=SIMILARITY_THRESHOLD
    )
    if is_valid and original:
        for i, name in enumerate(MESH_DF['phenotype_name']):
            if name == original:
                return MESH_DF['MeSHid'].iloc[i], name, score
    
    return None, None, 0

def match_keyword_to_ncbi(keyword):
    if not keyword or NCBI_DF is None or len(NCBI_DF) == 0:
        return None, None, 0
    
    keyword_norm = normalize_text(keyword)
    
    for i, name in enumerate(NCBI_DF['scientific_name']):
        if normalize_text(name) == keyword_norm:
            return NCBI_DF['ncbi_taxon_id'].iloc[i], name, 100
    
    matched_norm, original, score, is_valid = find_best_match(
        keyword, NCBI_DF['name_norm'].tolist(),
        NCBI_DF['scientific_name'].tolist(), threshold=SIMILARITY_THRESHOLD
    )
    if is_valid and original:
        for i, name in enumerate(NCBI_DF['scientific_name']):
            if name == original:
                return NCBI_DF['ncbi_taxon_id'].iloc[i], name, score
    
    return None, None, 0

def process_excel(file_path):
    try:
        df = pd.read_excel(file_path, dtype=str)
        
        required_cols = ['DOI', 'Keywords Plus']
        missing_cols = [col for col in required_cols if col not in df.columns]
        if missing_cols:
            return None, None, None, f"Missing required columns: {', '.join(missing_cols)}"
        
        doi_keywords = {}
        all_keywords = set()
        
        for idx, row in df.iterrows():
            doi = safe_str(row['DOI']) if pd.notna(row['DOI']) else ''
            keywords_str = safe_str(row['Keywords Plus']) if pd.notna(row['Keywords Plus']) else ''
            
            if not doi or not keywords_str:
                continue
            
            keywords = [k.strip() for k in keywords_str.split(';') if k.strip()]
            
            if doi not in doi_keywords:
                doi_keywords[doi] = []
            
            for k in keywords:
                k_norm = normalize_text(k)
                doi_keywords[doi].append({
                    'original': k,
                    'norm': k_norm
                })
                all_keywords.add(k_norm)
        
        print(f"Extracted {len(all_keywords)} unique keywords, {len(doi_keywords)} DOIs")
        
        keyword_mesh = {}
        keyword_ncbi = {}
        
        for kw_norm in all_keywords:
            original_kw = kw_norm
            for doi, kw_list in doi_keywords.items():
                for item in kw_list:
                    if item['norm'] == kw_norm:
                        original_kw = item['original']
                        break
                if original_kw != kw_norm:
                    break
            
            mesh_id, phenotype_name, mesh_sim = match_keyword_to_mesh(original_kw)
            if mesh_id:
                keyword_mesh[kw_norm] = (mesh_id, phenotype_name, mesh_sim)
            
            ncbi_id, taxonomy_name, ncbi_sim = match_keyword_to_ncbi(original_kw)
            if ncbi_id:
                keyword_ncbi[kw_norm] = (ncbi_id, taxonomy_name, ncbi_sim)
        
        print(f"Matched phenotypes: {len(keyword_mesh)} keywords")
        print(f"Matched microbes: {len(keyword_ncbi)} keywords")
        
        pair_to_dois = {}
        
        for doi, kw_list in doi_keywords.items():
            phenotypes = []
            microbes = []
            
            for item in kw_list:
                kw_norm = item['norm']
                
                if kw_norm in keyword_mesh:
                    mesh_id, phenotype_name, mesh_sim = keyword_mesh[kw_norm]
                    phenotypes.append({
                        'mesh_id': mesh_id,
                        'phenotype_name': phenotype_name,
                        'mesh_sim': mesh_sim,
                        'keyword': item['original']
                    })
                
                if kw_norm in keyword_ncbi:
                    ncbi_id, taxonomy_name, ncbi_sim = keyword_ncbi[kw_norm]
                    microbes.append({
                        'ncbi_id': ncbi_id,
                        'taxonomy_name': taxonomy_name,
                        'ncbi_sim': ncbi_sim,
                        'keyword': item['original']
                    })
            
            for p in phenotypes:
                for m in microbes:
                    pair_key = (p['mesh_id'], m['ncbi_id'])
                    
                    if pair_key not in pair_to_dois:
                        pair_to_dois[pair_key] = {
                            'mesh_id': p['mesh_id'],
                            'phenotype_name': p['phenotype_name'],
                            'mesh_sim': p['mesh_sim'],
                            'phenotype_keyword': p['keyword'],
                            'ncbi_id': m['ncbi_id'],
                            'taxonomy_name': m['taxonomy_name'],
                            'ncbi_sim': m['ncbi_sim'],
                            'microbe_keyword': m['keyword'],
                            'dois': []
                        }
                    pair_to_dois[pair_key]['dois'].append(doi)
        
        print(f"Generated {len(pair_to_dois)} phenotype-microbe pairs")
        
        if not pair_to_dois:
            return [], {'nodes': [], 'edges': []}, [], None
        
        table_results = []
        for pair_key, pair_info in pair_to_dois.items():
            doi_list = list(set(pair_info['dois']))
            
            gmrepo_url = f"https://gmrepo.humangut.info/phenotypes/{pair_info['mesh_id']}/{pair_info['ncbi_id']}#/"
            pair_info_str = f"{pair_info['phenotype_name']} (MeSH:{pair_info['mesh_id']}) → {pair_info['taxonomy_name']} (Taxon:{pair_info['ncbi_id']})"
            
            table_results.append({
                'Phenotype Keyword': pair_info['phenotype_keyword'],
                'Microbe Keyword': pair_info['microbe_keyword'],
                'DOI Count': len(doi_list),
                'Source DOIs': '; '.join(doi_list[:5]) + (f' ... and {len(doi_list)} total' if len(doi_list) > 5 else ''),
                'Phenotype': pair_info['phenotype_name'],
                'MeSH ID': pair_info['mesh_id'],
                'Phenotype Similarity (%)': f"{pair_info['mesh_sim']:.1f}",
                'Taxonomy': pair_info['taxonomy_name'],
                'NCBI Taxon ID': pair_info['ncbi_id'],
                'NCBI Similarity (%)': f"{pair_info['ncbi_sim']:.1f}",
                'GMRepo Link': gmrepo_url,
                'Pair Info': pair_info_str
            })
        
        # Build knowledge graph data
        phenotype_nodes = {}
        microbe_nodes = {}
        co_occurrence = {}
        
        for pair_key, pair_info in pair_to_dois.items():
            mesh_id = pair_info['mesh_id']
            ncbi_id = pair_info['ncbi_id']
            
            if mesh_id not in phenotype_nodes:
                phenotype_nodes[mesh_id] = {
                    'id': mesh_id,
                    'name': pair_info['phenotype_name'],
                    'category': 0,
                    'type': 'phenotype'
                }
            
            if ncbi_id not in microbe_nodes:
                microbe_nodes[ncbi_id] = {
                    'id': ncbi_id,
                    'name': pair_info['taxonomy_name'],
                    'category': 1,
                    'type': 'microbe'
                }
            
            co_occurrence[(mesh_id, ncbi_id)] = len(set(pair_info['dois']))
        
        nodes = list(phenotype_nodes.values()) + list(microbe_nodes.values())
        
        weights = list(co_occurrence.values())
        max_weight = max(weights) if weights else 1
        min_weight = min(weights) if weights else 1
        weight_range = max_weight - min_weight if max_weight > min_weight else 1
        
        edges = []
        for (mesh_id, ncbi_id), weight in co_occurrence.items():
            normalized_weight = 2 + 8 * (weight - min_weight) / weight_range
            edges.append({
                'source': mesh_id,
                'target': ncbi_id,
                'weight': weight,
                'lineWidth': normalized_weight,
                'value': weight
            })
        
        graph_data = {'nodes': nodes, 'edges': edges}
        
        all_links = [r['GMRepo Link'] for r in table_results if r['GMRepo Link']]
        
        return table_results, graph_data, all_links, None
        
    except Exception as e:
        import traceback
        traceback.print_exc()
        return None, None, None, f"Processing failed: {str(e)}"

def allowed_file(filename):
    return '.' in filename and filename.rsplit('.', 1)[1].lower() in app.config['ALLOWED_EXTENSIONS']

def generate_output_excel(table_results, base_name):
    excel_path = os.path.join(app.config['DOWNLOAD_FOLDER'], f"{base_name}_gmrepo_mapping.xlsx")
    df = pd.DataFrame(table_results)
    df.to_excel(excel_path, index=False)
    return excel_path

def generate_html(table_results, graph_data, base_name):
    html_path = os.path.join(app.config['DOWNLOAD_FOLDER'], f"{base_name}_gmrepo_mapping.html")
    
    table_data = json.dumps(table_results, ensure_ascii=False)
    graph_data_json = json.dumps(graph_data, ensure_ascii=False)
    
    total_pairs = len(table_results)
    all_dois = set()
    for r in table_results:
        doi_str = r['Source DOIs']
        if '...' in doi_str:
            parts = doi_str.split(' ...')[0]
            for d in parts.split('; '):
                if d and d.strip():
                    all_dois.add(d.strip())
        else:
            for d in doi_str.split('; '):
                if d and d.strip():
                    all_dois.add(d.strip())
    
    all_links = [r['GMRepo Link'] for r in table_results if r['GMRepo Link']]
    
    html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>GMRepo Mapping Results</title>
    <script src="https://cdn.jsdelivr.net/npm/echarts@5.4.3/dist/echarts.min.js">
    </script>
    <style>
        * {{ margin: 0; padding: 0; box-sizing: border-box; }}
        body {{ font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif; background: #f5f7fb; padding: 20px; color: #1e293b; }}
        .container {{ max-width: 1400px; margin: 0 auto; background: white; border-radius: 16px; box-shadow: 0 8px 30px rgba(0,0,0,0.08); padding: 30px; }}
        h1 {{ color: #1e293b; border-bottom: 3px solid #4a6cf7; padding-bottom: 15px; margin-bottom: 25px; display: flex; align-items: center; gap: 12px; flex-wrap: wrap; }}
        .section-title {{ font-size: 18px; font-weight: 600; color: #1e293b; margin: 25px 0 15px 0; padding-bottom: 10px; border-bottom: 2px solid #eef2f6; }}
        .stats {{ display: flex; gap: 20px; flex-wrap: wrap; margin-bottom: 25px; }}
        .stat-card {{ background: #f8fafc; padding: 15px 25px; border-radius: 8px; border: 1px solid #e2e8f0; }}
        .stat-number {{ font-size: 24px; font-weight: bold; color: #4a6cf7; }}
        .stat-label {{ color: #64748b; font-size: 14px; }}
        .graph-container {{ width: 100%; height: 550px; border: 1px solid #eef2f6; border-radius: 12px; background: #fafcff; }}
        .graph-legend {{ display: flex; gap: 30px; justify-content: center; font-size: 14px; color: #64748b; padding: 10px 0; flex-wrap: wrap; }}
        .graph-legend .dot {{ display: inline-block; width: 14px; height: 14px; border-radius: 50%; margin-right: 8px; vertical-align: middle; }}
        .dot-phenotype {{ background: #4a6cf7; }}
        .dot-microbe {{ background: #10b981; }}
        .graph-note {{ text-align: center; font-size: 12px; color: #94a3b8; margin-top: 8px; }}
        
        .table-container {{ overflow-x: auto; margin-top: 20px; border-radius: 8px; border: 1px solid #e2e8f0; }}
        .table-toolbar {{ display: flex; flex-wrap: wrap; gap: 15px; padding: 12px 15px; background: #f8fafc; border-bottom: 1px solid #e2e8f0; align-items: center; }}
        .table-toolbar label {{ font-size: 13px; color: #64748b; display: flex; align-items: center; gap: 6px; }}
        .table-toolbar select, .table-toolbar input {{ padding: 4px 10px; border: 1px solid #d0d8e8; border-radius: 6px; font-size: 13px; background: white; }}
        .table-toolbar input:focus, .table-toolbar select:focus {{ outline: none; border-color: #4a6cf7; }}
        .table-toolbar .filter-group {{ display: flex; flex-wrap: wrap; gap: 10px; align-items: center; }}
        .table-toolbar .stats-info {{ font-size: 13px; color: #94a3b8; margin-left: auto; }}
        table {{ width: 100%; border-collapse: collapse; font-size: 12px; }}
        th {{ background: #f1f5f9; padding: 10px 12px; text-align: left; font-weight: 600; border-bottom: 2px solid #e2e8f0; position: sticky; top: 0; z-index: 10; white-space: nowrap; cursor: pointer; user-select: none; }}
        th:hover {{ background: #e8ecf4; }}
        th .sort-icon {{ margin-left: 4px; font-size: 10px; color: #94a3b8; }}
        th.sorted-asc .sort-icon {{ color: #4a6cf7; }}
        th.sorted-desc .sort-icon {{ color: #4a6cf7; }}
        td {{ padding: 8px 12px; border-bottom: 1px solid #e2e8f0; word-wrap: break-word; vertical-align: top; }}
        tr:hover {{ background: #f8fafc; }}
        .link {{ color: #4a6cf7; text-decoration: none; word-break: break-all; }}
        .link:hover {{ text-decoration: underline; }}
        .badge {{ display: inline-block; padding: 2px 10px; border-radius: 12px; font-size: 11px; font-weight: 500; }}
        .badge-success {{ background: #d1fae5; color: #065f46; }}
        .badge-info {{ background: #e0e7ff; color: #4338ca; }}
        .badge-warning {{ background: #fef3c7; color: #92400e; }}
        .similarity-bar {{ display: inline-block; height: 6px; border-radius: 3px; background: #e2e8f0; width: 60px; }}
        .similarity-fill {{ height: 100%; border-radius: 3px; background: #4a6cf7; }}
        .pair-info {{ font-size: 11px; color: #64748b; }}
        .doi-cell {{ font-size: 11px; color: #64748b; max-width: 200px; word-break: break-all; }}
        .no-data {{ text-align: center; padding: 30px; color: #94a3b8; }}
        
        @media (max-width: 768px) {{ .container {{ padding: 15px; }} .stats {{ gap: 10px; }} .stat-card {{ padding: 10px 15px; }} .graph-container {{ height: 350px; }} .table-toolbar {{ flex-direction: column; align-items: stretch; }} .table-toolbar .stats-info {{ margin-left: 0; text-align: center; }} }}
    </style>
</head>
<body>
    <div class="container">
        <h1>
            <span>🔗 GMRepo Mapping Results</span>
            <span style="font-size:14px; font-weight:400; color:#94a3b8;">Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}</span>
        </h1>
        
        <div class="stats">
"""
    
    html_content += f"""
            <div class="stat-card"><div class="stat-number">{total_pairs}</div><div class="stat-label">Phenotype-Microbe Pairs</div></div>
            <div class="stat-card"><div class="stat-number">{len(all_dois)}</div><div class="stat-label">Associated DOIs</div></div>
            <div class="stat-card"><div class="stat-number">{len(all_links)}</div><div class="stat-label">GMRepo Links</div></div>
            <div class="stat-card"><div class="stat-number">60%</div><div class="stat-label">Similarity Threshold</div></div>
        </div>
        
        <div class="section-title">🧬 Phenotype-Microbe Knowledge Graph (DOI Co-occurrence)</div>
        <div class="graph-legend">
            <span><span class="dot dot-phenotype"></span>Phenotype / Disease</span>
            <span><span class="dot dot-microbe"></span>Microbe / Microbiota</span>
            <span style="color:#94a3b8;">Edge thickness = Co-occurrence frequency (appearances in same DOI)</span>
        </div>
        <div id="knowledgeGraph" class="graph-container"></div>
        <div class="graph-note">💡 The thicker the edge, the more frequently the phenotype and microbe co-occur in the same DOI</div>
        
        <div class="section-title">📊 Phenotype-Microbe Pairing Results</div>
        <div class="table-container">
            <div class="table-toolbar">
                <div class="filter-group">
                    <label>
                        🔍 Search:
                        <input type="text" id="searchInput" placeholder="Enter keyword..." oninput="filterTable()">
                    </label>
                    <label>
                        📊 Show:
                        <select id="showCount" onchange="filterTable()">
                            <option value="10">10</option>
                            <option value="25" selected>25</option>
                            <option value="50">50</option>
                            <option value="100">100</option>
                            <option value="all">All</option>
                        </select>
                    </label>
                </div>
                <span class="stats-info" id="tableStats">Total <span id="totalCount">{total_pairs}</span> records</span>
            </div>
            <div style="overflow-x:auto;">
                <table id="resultTable">
                    <thead>
                        <tr>
                            <th onclick="sortTable(0)">Phenotype Keyword <span class="sort-icon">⇅</span></th>
                            <th onclick="sortTable(1)">Microbe Keyword <span class="sort-icon">⇅</span></th>
                            <th onclick="sortTable(2)">DOI Count <span class="sort-icon">⇅</span></th>
                            <th>Source DOIs</th>
                            <th onclick="sortTable(4)">Phenotype <span class="sort-icon">⇅</span></th>
                            <th>MeSH ID</th>
                            <th onclick="sortTable(6)">Phenotype Similarity <span class="sort-icon">⇅</span></th>
                            <th onclick="sortTable(7)">Taxonomy <span class="sort-icon">⇅</span></th>
                            <th>NCBI ID</th>
                            <th onclick="sortTable(9)">NCBI Similarity <span class="sort-icon">⇅</span></th>
                            <th>GMRepo Link</th>
                            <th>Pair Info</th>
                        </tr>
                    </thead>
                    <tbody id="tableBody">
                    </tbody>
                </table>
            </div>
        </div>
    </div>
    
    <script>
        // ========== Knowledge Graph Data ==========
        var graphData = {graph_data_json};
        
        // ========== Table Data ==========
        var tableData = {table_data};
        var currentData = [];
        var sortColumn = -1;
        var sortAsc = true;
        
        // ========== Initialize Knowledge Graph ==========
        function initGraph() {{
            var chartDom = document.getElementById('knowledgeGraph');
            if (!chartDom) return;
            var myChart = echarts.init(chartDom);
            
            if (!graphData.nodes || graphData.nodes.length === 0) {{
                myChart.setOption({{
                    title: {{
                        text: 'No Data Available',
                        left: 'center',
                        top: 'center',
                        textStyle: {{ fontSize: 16, color: '#94a3b8' }}
                    }}
                }});
                return;
            }}
            
            var option = {{
                tooltip: {{
                    trigger: 'item',
                    formatter: function(params) {{
                        if (params.dataType === 'node') {{
                            var typeLabel = params.data.category === 0 ? 'Phenotype/Disease' : 'Microbe/Microbiota';
                            return '<strong>' + params.name + '</strong><br>Type: ' + typeLabel + '<br>ID: ' + params.data.id;
                        }} else {{
                            return '<strong>' + params.data.source + ' → ' + params.data.target + '</strong><br>Co-occurrences: ' + params.data.value + ' times';
                        }}
                    }}
                }},
                legend: {{
                    data: [
                        {{ name: 'Phenotype/Disease', icon: 'circle' }},
                        {{ name: 'Microbe/Microbiota', icon: 'circle' }}
                    ],
                    orient: 'horizontal',
                    left: 'center',
                    top: 10,
                    textStyle: {{ fontSize: 12, color: '#64748b' }}
                }},
                series: [{{
                    type: 'graph',
                    layout: 'force',
                    force: {{
                        repulsion: 300,
                        edgeLength: [80, 200],
                        gravity: 0.1,
                        layoutAnimation: true
                    }},
                    roam: true,
                    draggable: true,
                    data: graphData.nodes.map(function(node) {{
                        return {{
                            id: node.id,
                            name: node.name,
                            category: node.category,
                            symbolSize: node.category === 0 ? 45 : 35,
                            label: {{
                                show: true,
                                position: 'bottom',
                                fontSize: 11,
                                formatter: function(params) {{
                                    var name = params.name;
                                    return name.length > 14 ? name.substring(0, 12) + '...' : name;
                                }}
                            }},
                            itemStyle: {{
                                color: node.category === 0 ? '#4a6cf7' : '#10b981',
                                shadowBlur: 8,
                                shadowColor: 'rgba(0,0,0,0.1)'
                            }}
                        }};
                    }}),
                    edges: graphData.edges.map(function(edge) {{
                        return {{
                            source: edge.source,
                            target: edge.target,
                            lineStyle: {{
                                width: Math.min(edge.lineWidth, 10),
                                curveness: 0.2,
                                color: '#94a3b8'
                            }},
                            value: edge.value,
                            label: {{
                                show: edge.value > 1,
                                formatter: edge.value,
                                fontSize: 10,
                                color: '#94a3b8'
                            }}
                        }};
                    }}),
                    categories: [
                        {{ name: 'Phenotype/Disease', itemStyle: {{ color: '#4a6cf7' }} }},
                        {{ name: 'Microbe/Microbiota', itemStyle: {{ color: '#10b981' }} }}
                    ],
                    lineStyle: {{
                        color: 'source',
                        curveness: 0.2
                    }},
                    emphasis: {{
                        focus: 'adjacency',
                        lineStyle: {{
                            width: 3
                        }}
                    }},
                    zoom: 0.8,
                    roam: true
                }}]
            }};
            
            myChart.setOption(option);
            window.addEventListener('resize', function() {{ myChart.resize(); }});
            
            myChart.on('click', function(params) {{
                if (params.dataType === 'node') {{
                    var id = params.data.id;
                    if (id.startsWith('D')) {{
                        window.open('https://gmrepo.humangut.info/phenotypes/' + id, '_blank');
                    }} else {{
                        window.open('https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=' + id, '_blank');
                    }}
                }}
            }});
        }}
        
        // ========== Table Render Function ==========
        function renderTable(data) {{
            var tbody = document.getElementById('tableBody');
            if (!data || data.length === 0) {{
                tbody.innerHTML = '<tr><td colspan="12" class="no-data">No matching data found</td></tr>';
                document.getElementById('tableStats').innerHTML = 'Total 0 records';
                return;
            }}
            
            var html = '';
            for (var i = 0; i < data.length; i++) {{
                var r = data[i];
                var meshSim = parseFloat(r['Phenotype Similarity (%)']) || 0;
                var ncbiSim = parseFloat(r['NCBI Similarity (%)']) || 0;
                
                var meshSimBar = '<div class="similarity-bar"><div class="similarity-fill" style="width:' + meshSim + '%;"></div></div> ' + meshSim.toFixed(1) + '%';
                var ncbiSimBar = '<div class="similarity-bar"><div class="similarity-fill" style="width:' + ncbiSim + '%;"></div></div> ' + ncbiSim.toFixed(1) + '%';
                
                var linkDisplay = r['GMRepo Link'] ? r['GMRepo Link'].substring(0, 40) + '...' : '';
                
                html += '<tr>' +
                    '<td><strong>' + escapeHtml(r['Phenotype Keyword']) + '</strong></td>' +
                    '<td><strong>' + escapeHtml(r['Microbe Keyword']) + '</strong></td>' +
                    '<td>' + r['DOI Count'] + '</td>' +
                    '<td class="doi-cell">' + escapeHtml(r['Source DOIs']) + '</td>' +
                    '<td>' + escapeHtml(r['Phenotype']) + '</td>' +
                    '<td><span class="badge badge-info">' + escapeHtml(r['MeSH ID']) + '</span></td>' +
                    '<td>' + meshSimBar + '</td>' +
                    '<td>' + escapeHtml(r['Taxonomy']) + '</td>' +
                    '<td><span class="badge badge-info">' + escapeHtml(r['NCBI Taxon ID']) + '</span></td>' +
                    '<td>' + ncbiSimBar + '</td>' +
                    '<td>' + (r['GMRepo Link'] ? '<a href="' + r['GMRepo Link'] + '" target="_blank" class="link">' + linkDisplay + '</a>' : '-') + '</td>' +
                    '<td class="pair-info">' + escapeHtml(r['Pair Info']) + '</td>' +
                '</tr>';
            }}
            
            tbody.innerHTML = html;
            document.getElementById('tableStats').innerHTML = 'Total <span id="totalCount">' + data.length + '</span> records';
        }}
        
        function escapeHtml(text) {{
            if (!text) return '';
            var div = document.createElement('div');
            div.textContent = text;
            return div.innerHTML;
        }}
        
        function filterTable() {{
            var searchTerm = document.getElementById('searchInput').value.toLowerCase().trim();
            var showCount = document.getElementById('showCount').value;
            
            var filtered = tableData.filter(function(item) {{
                if (!searchTerm) return true;
                var searchFields = [
                    item['Phenotype Keyword'], item['Microbe Keyword'], item['Phenotype'], 
                    item['Taxonomy'], item['Pair Info'], item['MeSH ID'], 
                    item['NCBI Taxon ID'], item['Source DOIs']
                ];
                return searchFields.some(function(field) {{
                    return field && field.toLowerCase().indexOf(searchTerm) !== -1;
                }});
            }});
            
            if (sortColumn !== -1) {{
                var keys = ['Phenotype Keyword', 'Microbe Keyword', 'DOI Count', 'Source DOIs', 'Phenotype', 'MeSH ID', 'Phenotype Similarity (%)', 'Taxonomy', 'NCBI Taxon ID', 'NCBI Similarity (%)', 'GMRepo Link', 'Pair Info'];
                var key = keys[sortColumn];
                filtered.sort(function(a, b) {{
                    var valA = a[key] || '';
                    var valB = b[key] || '';
                    
                    if (key === 'DOI Count' || key === 'Phenotype Similarity (%)' || key === 'NCBI Similarity (%)') {{
                        valA = parseFloat(valA) || 0;
                        valB = parseFloat(valB) || 0;
                        return sortAsc ? valA - valB : valB - valA;
                    }}
                    
                    valA = String(valA).toLowerCase();
                    valB = String(valB).toLowerCase();
                    if (sortAsc) {{
                        return valA.localeCompare(valB);
                    }} else {{
                        return valB.localeCompare(valA);
                    }}
                }});
            }}
            
            currentData = filtered;
            if (showCount === 'all') {{
                renderTable(filtered);
            }} else {{
                var limit = parseInt(showCount) || 25;
                var sliced = filtered.slice(0, limit);
                renderTable(sliced);
                if (filtered.length > limit) {{
                    var tbody = document.getElementById('tableBody');
                    var html = tbody.innerHTML;
                    html += '<tr><td colspan="12" style="text-align:center; color:#94a3b8; padding:10px;">Showing first ' + limit + ' of ' + filtered.length + ' records (adjust "Show" to see more)</td></tr>';
                    tbody.innerHTML = html;
                }}
            }}
            
            document.getElementById('totalCount').textContent = filtered.length;
        }}
        
        function sortTable(colIndex) {{
            var keys = ['Phenotype Keyword', 'Microbe Keyword', 'DOI Count', 'Source DOIs', 'Phenotype', 'MeSH ID', 'Phenotype Similarity (%)', 'Taxonomy', 'NCBI Taxon ID', 'NCBI Similarity (%)', 'GMRepo Link', 'Pair Info'];
            
            if (sortColumn === colIndex) {{
                sortAsc = !sortAsc;
            }} else {{
                sortColumn = colIndex;
                sortAsc = true;
            }}
            
            var headers = document.querySelectorAll('#resultTable thead th');
            headers.forEach(function(th, idx) {{
                th.classList.remove('sorted-asc', 'sorted-desc');
                if (idx === colIndex) {{
                    th.classList.add(sortAsc ? 'sorted-asc' : 'sorted-desc');
                }}
            }});
            
            filterTable();
        }}
        
        // ========== Initialize ==========
        document.addEventListener('DOMContentLoaded', function() {{
            initGraph();
            filterTable();
        }});
    </script>
</body>
</html>
    """
    
    with open(html_path, 'w', encoding='utf-8') as f:
        f.write(html_content)
    
    return html_path

@app.route('/')
def index():
    return render_template('index.html')

@app.route('/upload', methods=['POST'])
def upload_file():
    try:
        if 'file' not in request.files:
            return jsonify({'error': 'No file uploaded'}), 400
        
        file = request.files['file']
        if file.filename == '':
            return jsonify({'error': 'File name is empty'}), 400
        
        if not allowed_file(file.filename):
            return jsonify({'error': 'Unsupported file format. Please upload .xlsx or .xls files'}), 400
        
        original_filename = secure_filename(file.filename)
        unique_id = str(uuid.uuid4())[:8]
        filename = f"{unique_id}_{original_filename}"
        file_path = os.path.join(app.config['UPLOAD_FOLDER'], filename)
        file.save(file_path)
        
        table_results, graph_data, all_links, error = process_excel(file_path)
        
        if error:
            os.remove(file_path)
            return jsonify({'error': error}), 400
        
        if not table_results:
            os.remove(file_path)
            return jsonify({'error': 'No phenotype-microbe pairs matched'}), 400
        
        base_name = f"{unique_id}_{os.path.splitext(original_filename)[0]}"
        excel_path = generate_output_excel(table_results, base_name)
        html_path = generate_html(table_results, graph_data, base_name)
        
        try:
            os.remove(file_path)
        except:
            pass
        
        # Statistics
        total_pairs = len(table_results)
        all_dois = set()
        for r in table_results:
            doi_str = r['Source DOIs']
            if '...' in doi_str:
                parts = doi_str.split(' ...')[0]
                for d in parts.split('; '):
                    if d and d.strip():
                        all_dois.add(d.strip())
            else:
                for d in doi_str.split('; '):
                    if d and d.strip():
                        all_dois.add(d.strip())
        
        return jsonify({
            'success': True,
            'total_pairs': total_pairs,
            'total_dois': len(all_dois),
            'total_links': len(all_links) if all_links else 0,
            'downloadExcel': f"/downloads/{os.path.basename(excel_path)}",
            'downloadHtml': f"/downloads/{os.path.basename(html_path)}",
            'gmrepoLinks': all_links[:10] if all_links else [],
            'message': 'Processing successful'
        })
        
    except Exception as e:
        import traceback
        traceback.print_exc()
        return jsonify({'error': f'Server error: {str(e)}'}), 500

@app.route('/downloads/<path:filename>')
def download_file(filename):
    file_path = os.path.join(app.config['DOWNLOAD_FOLDER'], filename)
    if not os.path.exists(file_path):
        return jsonify({'error': 'File not found'}), 404
    return send_file(file_path, as_attachment=False)

@app.route('/health')
def health():
    return jsonify({
        'status': 'healthy',
        'timestamp': datetime.now().isoformat(),
        'mesh_mapping': len(MESH_DF) if MESH_DF is not None else 0,
        'ncbi_mapping': len(NCBI_DF) if NCBI_DF is not None else 0
    })

if __name__ == '__main__':
    print("🚀 Starting GMRepo Mapping Service...")
    
    load_mapping_files()
    
    if not os.path.exists('templates/index.html'):
        with open('templates/index.html', 'w', encoding='utf-8') as f:
            f.write('''<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>GMRepo Keyword Mapping Tool</title>
    <link href="https://cdn.jsdelivr.net/npm/bootstrap@5.3.0-alpha1/dist/css/bootstrap.min.css" rel="stylesheet">
    <link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/bootstrap-icons@1.11.3/font/bootstrap-icons.min.css">
    <style>
        * { box-sizing: border-box; }
        body { background: linear-gradient(135deg, #f5f7fb 0%, #e8ecf4 100%); font-family: 'Segoe UI', Roboto, system-ui, sans-serif; min-height: 100vh; padding: 20px; }
        .container { max-width: 1000px; margin: 0 auto; }
        .main-card { border: none; border-radius: 24px; box-shadow: 0 20px 60px rgba(0,0,0,0.08); background: white; padding: 2.5rem; transition: all 0.3s ease; }
        .main-card:hover { box-shadow: 0 30px 80px rgba(0,0,0,0.12); }
        .header-icon { width: 48px; height: 48px; background: linear-gradient(135deg, #4a6cf7, #6a8cff); border-radius: 14px; display: flex; align-items: center; justify-content: center; color: white; font-size: 1.5rem; margin-right: 15px; }
        .title-section { display: flex; align-items: center; margin-bottom: 8px; }
        .title-section h2 { font-weight: 700; color: #1e293b; margin: 0; }
        .subtitle { color: #64748b; font-size: 0.95rem; margin-bottom: 25px; padding-left: 63px; }
        .upload-area { border: 2px dashed #d0d8e8; border-radius: 16px; padding: 3rem 1.5rem; text-align: center; background: #fafcff; cursor: pointer; transition: all 0.3s ease; }
        .upload-area:hover { background: #f0f5ff; border-color: #4a6cf7; transform: translateY(-2px); }
        .upload-area.dragover { background: #edf2ff; border-color: #4a6cf7; transform: scale(1.01); }
        .upload-area .icon-wrapper { width: 72px; height: 72px; background: linear-gradient(135deg, #eef2ff, #dbe4ff); border-radius: 50%; display: flex; align-items: center; justify-content: center; margin: 0 auto 16px; }
        .upload-area .icon-wrapper i { font-size: 2.5rem; color: #4a6cf7; }
        .upload-area h5 { font-weight: 600; color: #1e293b; margin-bottom: 4px; }
        .upload-area .hint { color: #94a3b8; font-size: 0.85rem; }
        .btn-primary-custom { background: linear-gradient(135deg, #4a6cf7, #5b7dfa); border: none; border-radius: 40px; padding: 11px 32px; font-weight: 600; color: white; transition: all 0.3s ease; box-shadow: 0 4px 15px rgba(74, 108, 247, 0.3); }
        .btn-primary-custom:hover { transform: translateY(-2px); box-shadow: 0 8px 25px rgba(74, 108, 247, 0.4); color: white; }
        .btn-primary-custom:disabled { opacity: 0.6; transform: none; }
        .file-status { font-size: 0.9rem; color: #64748b; }
        .file-status .file-name { color: #1e293b; font-weight: 500; }
        #resultArea { margin-top: 1.5rem; }
        .result-alert { border-radius: 14px; padding: 16px 20px; border: none; }
        .result-alert-success { background: #ecfdf5; color: #065f46; border-left: 4px solid #10b981; }
        .result-alert-danger { background: #fef2f2; color: #991b1b; border-left: 4px solid #ef4444; }
        .result-alert-info { background: #eff6ff; color: #1e40af; border-left: 4px solid #3b82f6; }
        .stats-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(160px, 1fr)); gap: 16px; margin: 20px 0; }
        .stat-card { background: #f8fafc; border-radius: 14px; padding: 18px 16px; text-align: center; border: 1px solid #eef2f6; transition: all 0.3s ease; }
        .stat-card:hover { transform: translateY(-3px); box-shadow: 0 8px 25px rgba(0,0,0,0.06); }
        .stat-number { font-size: 28px; font-weight: 700; line-height: 1.2; }
        .stat-number.primary { color: #4a6cf7; }
        .stat-number.success { color: #10b981; }
        .stat-number.info { color: #3b82f6; }
        .stat-number.warning { color: #f59e0b; }
        .stat-label { font-size: 0.8rem; color: #94a3b8; margin-top: 4px; font-weight: 500; text-transform: uppercase; letter-spacing: 0.5px; }
        .download-section { display: flex; flex-wrap: wrap; gap: 12px; justify-content: center; margin-top: 16px; padding-top: 16px; border-top: 1px solid #eef2f6; }
        .btn-outline-download { border-radius: 30px; padding: 8px 20px; font-weight: 500; font-size: 0.9rem; transition: all 0.3s ease; }
        .btn-outline-download:hover { transform: translateY(-2px); }
        .preview-container { margin-top: 20px; border-radius: 14px; overflow: hidden; border: 1px solid #eef2f6; background: #fafcff; }
        .preview-header { padding: 12px 16px; background: #f8fafc; border-bottom: 1px solid #eef2f6; font-size: 0.85rem; color: #64748b; display: flex; align-items: center; gap: 8px; }
        .preview-header i { color: #4a6cf7; }
        .preview-iframe { width: 100%; height: 400px; border: none; }
        .footer-note { margin-top: 2rem; text-align: center; color: #94a3b8; font-size: 0.85rem; }
        .footer-note i { margin: 0 4px; }
        .spinner-border-sm { width: 1.2rem; height: 1.2rem; }
        @media (max-width: 768px) { .main-card { padding: 1.5rem; } .title-section h2 { font-size: 1.4rem; } .subtitle { padding-left: 0; } .stats-grid { grid-template-columns: repeat(2, 1fr); } .stat-number { font-size: 22px; } }
        @media (max-width: 480px) { .stats-grid { grid-template-columns: 1fr 1fr; gap: 10px; } .stat-card { padding: 12px; } .upload-area { padding: 2rem 1rem; } }
    </style>
</head>
<body>
    <div class="container">
        <div class="main-card">
            <div class="title-section">
                <div class="header-icon"><i class="bi bi-link-45deg"></i></div>
                <h2>GMRepo Keyword Mapping Tool</h2>
            </div>
            <p class="subtitle">Upload an Excel file containing <strong>DOI</strong> and <strong>Keywords Plus</strong> columns to automatically map phenotypes (MeSH) and taxonomy (NCBI), generate GMRepo links, and build a knowledge graph.</p>
            <div class="alert alert-info small py-2 px-3" style="border-radius:12px; background:#eff6ff; border:1px solid #bfdbfe; color:#1e40af;">
                <i class="bi bi-database me-1"></i> Mapping data: <strong>templates/GMrepo_phenotype.xlsx</strong> and <strong>templates/ncbi_taxonomy_id_mapping.xlsx</strong>
                <span class="badge bg-primary bg-opacity-10 text-primary ms-2">Similarity threshold 60%</span>
                <span class="badge bg-success bg-opacity-10 text-success ms-2">Automatically replaces - with space</span>
                <span class="badge bg-info bg-opacity-10 text-info ms-2">Case-insensitive</span>
                <span class="badge bg-warning bg-opacity-10 text-warning ms-2">DOI co-occurrence based</span>
            </div>
            <form id="uploadForm" enctype="multipart/form-data">
                <div class="upload-area" id="dropZone">
                    <div class="icon-wrapper"><i class="bi bi-file-earmark-excel"></i></div>
                    <h5>Click or drag to upload .xlsx file</h5>
                    <p class="hint">Supports .xlsx format with columns: DOI, Keywords Plus</p>
                    <input type="file" id="fileInput" name="file" accept=".xlsx" style="display:none;">
                </div>
                <div class="mt-4 d-flex justify-content-between align-items-center flex-wrap gap-2">
                    <button type="submit" id="submitBtn" class="btn btn-primary-custom">
                        <span id="submitText"><i class="bi bi-play-fill me-1"></i> Start Mapping</span>
                        <span id="loadingSpinner" class="spinner-border spinner-border-sm d-none" role="status"></span>
                    </button>
                    <span class="file-status" id="fileStatus"><i class="bi bi-file-earmark me-1"></i> No file selected</span>
                </div>
            </form>
            <div id="resultArea"></div>
        </div>
        <div class="footer-note">
            <i class="bi bi-gear"></i> Matching engine: rapidfuzz | Similarity threshold: 60% | DOI co-occurrence knowledge graph | Table supports sorting and filtering
        </div>
    </div>
    <script>
        (function() {
            const fileInput = document.getElementById('fileInput');
            const dropZone = document.getElementById('dropZone');
            const fileStatus = document.getElementById('fileStatus');
            const submitBtn = document.getElementById('submitBtn');
            const submitText = document.getElementById('submitText');
            const loadingSpinner = document.getElementById('loadingSpinner');
            const resultArea = document.getElementById('resultArea');

            dropZone.addEventListener('click', () => fileInput.click());
            dropZone.addEventListener('dragover', (e) => { e.preventDefault(); dropZone.classList.add('dragover'); });
            dropZone.addEventListener('dragleave', () => { dropZone.classList.remove('dragover'); });
            dropZone.addEventListener('drop', (e) => {
                e.preventDefault();
                dropZone.classList.remove('dragover');
                if (e.dataTransfer.files.length) {
                    fileInput.files = e.dataTransfer.files;
                    updateFileStatus(fileInput.files[0]);
                }
            });
            fileInput.addEventListener('change', () => {
                if (fileInput.files.length) { updateFileStatus(fileInput.files[0]); } 
                else { fileStatus.innerHTML = '<i class="bi bi-file-earmark me-1"></i> No file selected'; }
            });

            function updateFileStatus(file) {
                const size = (file.size / 1024).toFixed(1);
                fileStatus.innerHTML = `<i class="bi bi-check-circle-fill text-success me-1"></i><span class="file-name">${file.name}</span><span class="text-muted">(${size} KB)</span>`;
            }

            function setLoading(loading) {
                if (loading) {
                    submitBtn.disabled = true;
                    submitText.innerHTML = '<span class="spinner-border spinner-border-sm me-2" role="status"></span> Processing...';
                    loadingSpinner.classList.remove('d-none');
                } else {
                    submitBtn.disabled = false;
                    submitText.innerHTML = '<i class="bi bi-play-fill me-1"></i> Start Mapping';
                    loadingSpinner.classList.add('d-none');
                }
            }

            function renderResult(data) {
                let statsHtml = `
                    <div class="stats-grid">
                        <div class="stat-card"><div class="stat-number primary">${data.total_pairs || 0}</div><div class="stat-label">Phenotype-Microbe Pairs</div></div>
                        <div class="stat-card"><div class="stat-number success">${data.total_dois || 0}</div><div class="stat-label">Associated DOIs</div></div>
                        <div class="stat-card"><div class="stat-number info">${data.total_links || 0}</div><div class="stat-label">GMRepo Links</div></div>
                    </div>
                `;
                let downloadHtml = `
                    <div class="download-section">
                        <a href="${data.downloadExcel}" class="btn btn-outline-primary btn-outline-download" target="_blank"><i class="bi bi-file-earmark-excel me-1"></i> Download Excel</a>
                        <a href="${data.downloadHtml}" class="btn btn-outline-success btn-outline-download" target="_blank"><i class="bi bi-eye me-1"></i> View HTML</a>
                    </div>
                `;
                let previewHtml = `<div class="preview-container"><div class="preview-header"><i class="bi bi-layout-three-columns"></i> Visualization Preview (knowledge graph + sortable/filterable table)</div><iframe src="${data.downloadHtml}" class="preview-iframe" loading="lazy"></iframe></div>`;
                return `<div class="result-alert result-alert-success"><i class="bi bi-check-circle-fill me-2"></i> Processing complete!</div>${statsHtml}${downloadHtml}${previewHtml}`;
            }

            document.getElementById('uploadForm').addEventListener('submit', async (e) => {
                e.preventDefault();
                if (!fileInput.files || fileInput.files.length === 0) {
                    resultArea.innerHTML = `<div class="result-alert result-alert-danger"><i class="bi bi-exclamation-triangle-fill me-2"></i> Please select an Excel file first</div>`;
                    return;
                }
                const file = fileInput.files[0];
                const formData = new FormData();
                formData.append('file', file);
                setLoading(true);
                resultArea.innerHTML = `<div class="result-alert result-alert-info"><i class="bi bi-hourglass-split me-2"></i> Processing, please wait...</div>`;
                try {
                    const response = await fetch('/upload', { method: 'POST', body: formData });
                    const data = await response.json();
                    if (!response.ok) throw new Error(data.error || 'Processing failed');
                    if (data.success) { resultArea.innerHTML = renderResult(data); } 
                    else { throw new Error(data.error || 'Processing failed'); }
                } catch (err) {
                    resultArea.innerHTML = `<div class="result-alert result-alert-danger"><i class="bi bi-x-circle-fill me-2"></i> Error: ${err.message}</div>`;
                } finally { setLoading(false); }
            });

            fetch('/health').then(res => res.json()).then(data => {
                if (data.biobert_available !== undefined) {
                    document.getElementById('engineName').textContent = data.biobert_available ? 'BioBERT' : 'rapidfuzz';
                }
            }).catch(() => {});
        })();
    </script>
</body>
</html>''')
        print("✅ Created index.html")
    
    print(f"""
    ✅ Service started successfully!
    📂 Upload directory: {app.config['UPLOAD_FOLDER']}
    📂 Download directory: {app.config['DOWNLOAD_FOLDER']}
    📊 Phenotype mapping: {len(MESH_DF) if MESH_DF is not None else 0} records
    📊 NCBI mapping: {len(NCBI_DF) if NCBI_DF is not None else 0} records
    🎯 Similarity threshold: {SIMILARITY_THRESHOLD}%
    🌐 Access URL: http://localhost:5000
    🏥 Health check: http://localhost:5000/health
    """)
    
    app.run(debug=True, host='0.0.0.0', port=5000)