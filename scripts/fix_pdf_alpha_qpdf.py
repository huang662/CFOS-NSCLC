"""Fix PDF alpha using qpdf --stream-data=uncompress to edit raw PDF streams.

This approach:
1. Decompresses PDF streams with qpdf
2. Replaces /CA 0 with /CA 1 in raw PDF content
3. Recompresses with qpdf

This preserves all font embedding and structure.
"""
import subprocess
import re
from pathlib import Path

PDF_DIR = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc/results/manuscript/natcomm_v17_pdf')
TABLE_DIR = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc/results/manuscript/natcomm_v17_tables')
QPDF = '/Users/huangjianhuang/Library/Application Support/TRAE SOLO CN/ModularData/ai-agent/vm/tools/bin/qpdf'

fixed = 0
for pdf_dir in [PDF_DIR, TABLE_DIR]:
    for p in sorted(pdf_dir.glob('*.pdf')):
        # Step 1: Check if file has alpha
        try:
            import pypdf
            r = pypdf.PdfReader(str(p))
            has_alpha = False
            for page in r.pages:
                resources = page.get('/Resources', {})
                extgstate = resources.get('/ExtGState', {}) if resources else {}
                if hasattr(extgstate, 'get_object'):
                    extgstate = extgstate.get_object()
                if hasattr(extgstate, 'items'):
                    for k, v in extgstate.items():
                        obj = v.get_object() if hasattr(v, 'get_object') else v
                        ca = obj.get('/CA') if hasattr(obj, 'get') else None
                        ca2 = obj.get('/ca') if hasattr(obj, 'get') else None
                        if (ca is not None and ca != 1) or (ca2 is not None and ca2 != 1):
                            has_alpha = True
                            break
                if has_alpha:
                    break
            
            if not has_alpha:
                continue
        except Exception as e:
            print(f'  Check error {p.name}: {e}')
            continue
        
        # Step 2: Use qpdf to decompress
        tmp1 = p.with_suffix('.tmp1.pdf')
        tmp2 = p.with_suffix('.tmp2.pdf')
        
        try:
            # Decompress
            r1 = subprocess.run([QPDF, '--qdf', '--object-streams=disable', 
                                str(p), str(tmp1)], 
                               capture_output=True, text=True, timeout=30)
            if r1.returncode != 0:
                print(f'  QPDF decompress fail {p.name}: {r1.stderr[:100]}')
                continue
            
            # Replace /CA 0 with /CA 1 in raw content
            with open(tmp1, 'rb') as f:
                content = f.read()
            
            # Pattern: /CA 0 -> /CA 1
            content = content.replace(b'/CA 0', b'/CA 1')
            
            with open(tmp1, 'wb') as f:
                f.write(content)
            
            # Recompress
            r2 = subprocess.run([QPDF, str(tmp1), str(tmp2)],
                               capture_output=True, text=True, timeout=30)
            if r2.returncode != 0:
                print(f'  QPDF recompress fail {p.name}: {r2.stderr[:100]}')
                continue
            
            tmp2.replace(p)
            fixed += 1
            print(f'  Fixed: {p.name}')
            
        except Exception as e:
            print(f'  Error {p.name}: {e}')
        finally:
            tmp1.unlink(missing_ok=True)
            tmp2.unlink(missing_ok=True)

print(f'\nTotal fixed: {fixed}')
