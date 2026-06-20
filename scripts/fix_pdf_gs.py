"""Post-process all PDFs with Ghostscript to remove transparency."""
import subprocess
import os
from pathlib import Path

PDF_DIR = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc/results/manuscript/natcomm_v17_pdf')
TABLE_DIR = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc/results/manuscript/natcomm_v17_tables')
GS = '/Users/huangjianhuang/Library/Application Support/TRAE SOLO CN/ModularData/ai-agent/vm/tools/bin/gs'
GS_LIB = '/Users/huangjianhuang/Library/Application Support/TRAE SOLO CN/ModularData/ai-agent/vm/tools/opt/ghostscript/10.07.1/share/ghostscript/Resource/Init:/Users/huangjianhuang/Library/Application Support/TRAE SOLO CN/ModularData/ai-agent/vm/tools/opt/ghostscript/10.07.1/share/ghostscript/lib:/Users/huangjianhuang/Library/Application Support/TRAE SOLO CN/ModularData/ai-agent/vm/tools/opt/ghostscript/10.07.1/share/ghostscript/Resource'

env = os.environ.copy()
env['GS_LIB'] = GS_LIB

fixed = 0
for pdf_dir in [PDF_DIR, TABLE_DIR]:
    for p in sorted(pdf_dir.glob('*.pdf')):
        tmp = p.with_suffix('.tmp.pdf')
        try:
            result = subprocess.run([
                GS,
                '-dNOPAUSE', '-dBATCH', '-dQUIET',
                '-dPrinted',
                '-dSubsetFonts=true',
                '-dEmbedAllFonts=true',
                '-sDEVICE=pdfwrite',
                '-sOutputFile=' + str(tmp),
                str(p)
            ], capture_output=True, text=True, timeout=30, env=env)
            
            if result.returncode == 0 and tmp.exists():
                tmp.replace(p)
                fixed += 1
                print(f'  Fixed: {p.name}')
            else:
                print(f'  FAIL: {p.name}: {result.stderr[:120]}')
        except Exception as e:
            print(f'  ERROR: {p.name}: {e}')

print(f'\nTotal fixed: {fixed}')
