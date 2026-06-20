"""Fix PDF transparency by converting to PostScript and back to PDF.

This round-trip through PostScript flattens all transparency/alpha,
making PDFs fully Photoshop-compatible.
"""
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
failed = 0
for pdf_dir in [PDF_DIR, TABLE_DIR]:
    for p in sorted(pdf_dir.glob('*.pdf')):
        ps_tmp = p.with_suffix('.tmp.ps')
        pdf_tmp = p.with_suffix('.tmp2.pdf')
        try:
            # Step 1: PDF -> PS
            r1 = subprocess.run([
                GS, '-dNOPAUSE', '-dBATCH', '-dQUIET',
                '-sDEVICE=ps2write',
                '-sOutputFile=' + str(ps_tmp),
                str(p)
            ], capture_output=True, text=True, timeout=30, env=env)
            
            if r1.returncode != 0 or not ps_tmp.exists():
                print(f'  PS FAIL: {p.name}')
                failed += 1
                continue
            
            # Step 2: PS -> PDF (flattened, no transparency)
            r2 = subprocess.run([
                GS, '-dNOPAUSE', '-dBATCH', '-dQUIET',
                '-dNOTRANSPARENCY',
                '-dPrinted',
                '-dSubsetFonts=true',
                '-dEmbedAllFonts=true',
                '-sDEVICE=pdfwrite',
                '-dCompatibilityLevel=1.4',
                '-sOutputFile=' + str(pdf_tmp),
                str(ps_tmp)
            ], capture_output=True, text=True, timeout=30, env=env)
            
            ps_tmp.unlink(missing_ok=True)
            
            if r2.returncode == 0 and pdf_tmp.exists():
                pdf_tmp.replace(p)
                fixed += 1
            else:
                pdf_tmp.unlink(missing_ok=True)
                print(f'  PDF FAIL: {p.name}')
                failed += 1
        except Exception as e:
            ps_tmp.unlink(missing_ok=True)
            pdf_tmp.unlink(missing_ok=True)
            print(f'  ERROR: {p.name}: {e}')
            failed += 1

print(f'\nTotal fixed: {fixed}, failed: {failed}')
