# ISSUES, fix/t16e (F3/F4 terminal extension, 2026-12-10)

Root cause / spec: ceshi_eval/rootcause/f4_lowcx/REPORT.txt (E = /media/cody/f951013e-978d-46f4-bc14-0777e9ca2566/hifimt_bench/ceshi_eval).

| id | symptom | evidence | status |
|---|---|---|---|
| T16e-1 | PCR primer / adapter (SMART/ULI AAGCAGTGGTATCAACGCAGAGT) left untrimmed in some HiFi libraries (ERR13725951: ~580k exact hits per strand in 4 Gb) ends every read molecule at a PCR dropout; read tails carry the primer. S1 primer cutting in circ.extend_terminals (prototype: E/rootcause/f4_lowcx/code_fix, ADAPTERS + _cut_left/right_tail) was NOT implemented: without it the prototype gave 14865 bp with no primer in the contig (x_noadapter2.py), so its necessity is unproven. Open: (a) does an untrimmed primer ever enter the consensus extension on other data, (b) primer tails inflate the "beyond" count of F4 (tails > consensus + 20) and could block terminal_dropout; (c) adapter trimming may belong in reads QC (asmqc readqc) rather than in circ. | REPORT.txt section 1, 4 | open (Opus decision 2026-12-10: not done in t16e) |
