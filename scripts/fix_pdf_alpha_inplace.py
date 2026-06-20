"""Fix PDF alpha by directly modifying ExtGState /CA values in-place.

This preserves embedded fonts (unlike GS PDF->PS->PDF conversion)
while setting all alpha values to 1 for Photoshop compatibility.
"""
import pypdf
from pypdf.generic import NameObject, NumberObject
from pathlib import Path

PDF_DIR = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc/results/manuscript/natcomm_v17_pdf')
TABLE_DIR = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc/results/manuscript/natcomm_v17_tables')

fixed = 0
for pdf_dir in [PDF_DIR, TABLE_DIR]:
    for p in sorted(pdf_dir.glob('*.pdf')):
        try:
            r = pypdf.PdfReader(str(p))
        except Exception as e:
            print(f'  ERROR reading {p.name}: {e}')
            continue
        
        modified = False
        for page in r.pages:
            resources = page.get('/Resources')
            if not resources:
                continue
            
            extgstate = resources.get('/ExtGState')
            if not extgstate:
                continue
            
            if hasattr(extgstate, 'get_object'):
                extgstate = extgstate.get_object()
            
            for key in list(extgstate.keys()):
                gs = extgstate[key]
                if hasattr(gs, 'get_object'):
                    gs = gs.get_object()
                
                ca = gs.get('/CA')
                ca_lower = gs.get('/ca')
                
                needs_fix = False
                if ca is not None and ca != 1:
                    needs_fix = True
                if ca_lower is not None and ca_lower != 1:
                    needs_fix = True
                
                if needs_fix:
                    gs[NameObject('/CA')] = NumberObject(1)
                    gs[NameObject('/ca')] = NumberObject(1)
                    modified = True
        
        if modified:
            w = pypdf.PdfWriter()
            w.clone_document_from_reader(r)
            with open(str(p), 'wb') as f:
                w.write(f)
            fixed += 1
            print(f'  Fixed: {p.name}')

print(f'\nTotal fixed: {fixed}')
