import argparse
import gzip

OUTPUT_COLUMNS = [
    'contig', 'position',
    'n_alt_count',
    'n_ref_count',
    't_alt_count',
    't_ref_count',
    'failure_reasons', 'judgement', 't_lod', 'tumor_name', 'normal_name', 'ref_allele', 'alt_allele'
]

def _open_vcf(vcf_path):
    if str(vcf_path).endswith('.gz'):
        return gzip.open(vcf_path, 'rt')
    return open(vcf_path, 'rt')

def stream_vcf_to_callstats(input_vcf, output_vcf):
    normal_sample = None
    tumor_sample = None
    headerline = None
    tumor_col_idx = None
    normal_col_idx = None
    depth_ix = None

    with _open_vcf(input_vcf) as fin, open(output_vcf, 'wt') as fout:
        fout.write('\t'.join(OUTPUT_COLUMNS) + '\n')

        for line in fin:
            if line.startswith('##'):
                if line.startswith('##normal_sample='):
                    normal_sample = line.rstrip('\r\n').split('=', 1)[1]
                elif line.startswith('##tumor_sample='):
                    tumor_sample = line.rstrip('\r\n').split('=', 1)[1]
                continue

            if line.startswith('#CHROM') or line.startswith('#'):
                headerline = line.rstrip('\r\n').split('\t')
                samples = headerline[9:]
                if not tumor_sample or not normal_sample:
                    if len(samples) >= 2:
                        for s in samples:
                            if ('tumor' in s.lower() or 'tumour' in s.lower()) and not tumor_sample:
                                tumor_sample = s
                            elif ('normal' in s.lower() or 'blood' in s.lower() or 'germline' in s.lower()) and not normal_sample:
                                normal_sample = s
                        if not tumor_sample and not normal_sample:
                            tumor_sample, normal_sample = samples[0], samples[1]
                        elif not tumor_sample:
                            tumor_sample = [s for s in samples if s != normal_sample][0]
                        elif not normal_sample:
                            normal_sample = [s for s in samples if s != tumor_sample][0]

                if tumor_sample in headerline and normal_sample in headerline:
                    tumor_col_idx = headerline.index(tumor_sample)
                    normal_col_idx = headerline.index(normal_sample)
                else:
                    raise ValueError(f"Could not locate tumor ('{tumor_sample}') and normal ('{normal_sample}') columns in VCF header: {headerline}")
                continue

            parts = line.rstrip('\r\n').split('\t')
            if len(parts) < 11:
                continue

            flt = parts[6]
            if flt != 'PASS' and flt != 'normal_artifact':
                continue

            if depth_ix is None:
                counts_format = parts[8].split(':')
                depth_ix = counts_format.index('AD')

            spl_t = parts[tumor_col_idx].split(':')
            spl_n = parts[normal_col_idx].split(':')

            n_ad = spl_n[depth_ix].split(',')
            t_ad = spl_t[depth_ix].split(',')

            n_ref_count = float(int(n_ad[0]))
            n_alt_count = float(int(n_ad[1]))
            t_ref_count = float(int(t_ad[0]))
            t_alt_count = float(int(t_ad[1]))

            t_lod_val = 0.0
            for info in parts[7].split(';'):
                if info.startswith('TLOD='):
                    t_lod_val = float(info.split('=', 1)[1].split(',')[0])
                    break

            failure_reasons = flt if flt != 'PASS' else ''
            judgement = 'KEEP' if flt == 'PASS' else 'REJECT'

            row_out = [
                parts[0],
                parts[1],
                str(n_alt_count),
                str(n_ref_count),
                str(t_alt_count),
                str(t_ref_count),
                failure_reasons,
                judgement,
                str(t_lod_val),
                tumor_sample,
                normal_sample,
                parts[3],
                parts[4]
            ]
            fout.write('\t'.join(row_out) + '\n')

def formatMutect2Output(vcf):
    import tempfile
    import os
    import pandas as pd
    with tempfile.NamedTemporaryFile(mode='w+', delete=False, suffix='.callstats') as tmp:
        tmp_path = tmp.name
    try:
        stream_vcf_to_callstats(vcf, tmp_path)
        return pd.read_csv(tmp_path, sep='\t', dtype={'contig': str, 'failure_reasons': str}, keep_default_na=False)
    finally:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)

if __name__ == '__main__':
    if 'snakemake' in globals():
        in_vcf = snakemake.input['vcf']
        out_vcf = snakemake.output['callstats']
    else:
        parser = argparse.ArgumentParser(
            prog='vcf2callstats',
            description='',
            epilog=''
        )
        parser.add_argument('input_vcf')
        parser.add_argument('output_vcf')
        args = parser.parse_args()
        in_vcf = args.input_vcf
        out_vcf = args.output_vcf

    print(in_vcf)
    print(out_vcf)
    stream_vcf_to_callstats(in_vcf, out_vcf)
