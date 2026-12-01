with open("app.py", "r", encoding="utf-8", errors="ignore") as f:
    lines = f.readlines()

clean_lines = []
for line in lines:
    # Strip any corrupted non-ASCII mojibake characters first
    ascii_line = "".join(ch for ch in line if ord(ch) < 128)

    if 'page_icon="' in ascii_line:
        ascii_line = f'    page_icon="{chr(0x1F9EC)}",\n'
    elif 'st.title("' in ascii_line:
        ascii_line = f'st.title("{chr(0x1F9EC)} EpiRepair-CRISPR: Epigenome- & Repair-Aware Therapeutic Guide Design")\n'
    elif 'Gene / Multi-FASTA Designer"' in ascii_line:
        ascii_line = f'    "{chr(0x1F3AF)} Gene / Multi-FASTA Designer",\n'
    elif 'Off-Target Evaluator"' in ascii_line:
        ascii_line = f'    "{chr(0x1F6E1)} Off-Target Evaluator",\n'
    elif 'Clinical & Isoform Screener"' in ascii_line:
        ascii_line = f'    "{chr(0x1F3E5)} Clinical & Isoform Screener",\n'
    elif 'Benchmark Figures"' in ascii_line:
        ascii_line = f'    "{chr(0x1F4CA)} Benchmark Figures",\n'
    elif 'Error-Rate Audit"' in ascii_line:
        ascii_line = f'    "{chr(0x1F4C9)} Error-Rate Audit",\n'
    elif 'Publication Report Export"' in ascii_line:
        ascii_line = f'    "{chr(0x1F4C4)} Publication Report Export",\n'
    elif 'st.subheader("' in ascii_line and 'Wet-Lab BbsI' in ascii_line:
        ascii_line = f'        st.subheader("{chr(0x1F9EA)} Wet-Lab BbsI Cloning Oligos, Modified sgRNAs & NGS Amplicon PCR Primers")\n'
    elif 'st.subheader("' in ascii_line and 'Paired Dual-sgRNA' in ascii_line:
        ascii_line = f'        st.subheader("{chr(0x2702)} Paired Dual-sgRNA Exon / Enhancer Excision Designer")\n'
    elif 'st.subheader("' in ascii_line and 'Biophysical & Statistical' in ascii_line:
        ascii_line = f'    st.subheader("{chr(0x1F4C9)} Biophysical & Statistical Error-Rate Audit")\n'
    elif 'st.subheader("' in ascii_line and 'Publication-Graded Dossier' in ascii_line:
        ascii_line = f'    st.subheader("{chr(0x1F4C4)} Publication-Graded Dossier Export (Word .docx & Camera-Ready PDF)")\n'
    elif 'Export Full Publication Report as Word' in ascii_line:
        ascii_line = f'                "{chr(0x1F4D8)} Export Full Publication Report as Word (.docx)",\n'
    elif 'Export Full Publication Report as PDF' in ascii_line:
        ascii_line = f'                "{chr(0x1F4D5)} Export Full Publication Report as PDF (.pdf)",\n'

    clean_lines.append(ascii_line)

with open("app.py", "w", encoding="utf-8") as f:
    f.writelines(clean_lines)

print("SUCCESS: Cleaned all mojibake and restored true Unicode emojis.")