#!/usr/bin/env python3
"""
bin/vcf_to_classifycnv_bed.py

Converts input VCF/BCF to a 4-column BED file (chrom, start, end, type: DEL/DUP)
required by ClassifyCNV.py.
"""

import sys
import pysam

def main():
    if len(sys.argv) < 3:
        sys.exit(f"Usage: {sys.argv[0]} <input.vcf.gz> <output.bed>")

    vcf_path = sys.argv[1]
    bed_path = sys.argv[2]

    v = pysam.VariantFile(vcf_path)
    count = 0
    with open(bed_path, 'w') as out:
        for rec in v:
            # Determine SV type
            alts_str = "".join(str(a) for a in (rec.alts or []))
            info_svtype = str(rec.info.get('SVTYPE', ''))
            
            if '<DEL>' in alts_str or 'DEL' in info_svtype or 'DEL' in alts_str:
                svtype = 'DEL'
            elif '<DUP>' in alts_str or 'DUP' in info_svtype or 'DUP' in alts_str:
                svtype = 'DUP'
            else:
                svtype = 'CNV'

            end = rec.stop
            if 'END' in rec.info:
                val = rec.info['END']
                end = val[0] if isinstance(val, (list, tuple)) else val
            elif 'SVLEN' in rec.info:
                val = rec.info['SVLEN']
                svlen = abs(val[0] if isinstance(val, (list, tuple)) else val)
                if svlen > 0:
                    end = rec.pos + svlen

            # Ensure valid BED coordinates (start must be < end)
            start = rec.pos
            if end <= start:
                end = start + 1

            out.write(f"{rec.chrom}\t{start}\t{end}\t{svtype}\n")
            count += 1

    print(f"[vcf_to_classifycnv_bed] Extracted {count} variants into {bed_path}")

if __name__ == '__main__':
    main()
