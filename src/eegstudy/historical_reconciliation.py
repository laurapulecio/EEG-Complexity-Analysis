"""Compare numeric manuscript Hurst table cells to normalized workbook cells.

Only the requested, captioned result tables are extracted. No demographics
or ancillary manuscript/workbook content is included.
"""
import re

BANDS = ("delta", "theta", "alpha", "beta")
CONDITIONS = {"Sedado":"SED", "Ojos abiertos":"EO", "Ojos cerrados":"EC"}
KEYS = ("subject","condition","channel","band")


def manuscript_band_rows(text):
    rows=[]
    seen=set()
    for m in re.finditer(r"\\begin\{table\}.*?\\end\{table\}",text,re.S):
        table=m.group()
        subject=re.search(r"\\caption\{Exponentes de Hurst sujeto (\d+)\}",table)
        if not subject:
            continue
        channel=None
        for lineno,line in enumerate(table.splitlines(),text[:m.start()].count("\n")+1):
            if "multicolumn" in line:
                match=re.search(r"\b(C3|C4|P3|P4|Fz)\b",line)
                channel=match.group() if match else None
            else:
                match=re.match(r"\s*(Sedado|Ojos abiertos|Ojos cerrados)\s*&\s*(.*?)\s*\\\\",line)
                if not match:
                    continue
                values=match.group(2).split("&")
                if not channel or len(values)!=4:
                    raise ValueError(f"Unrecognized band row at line {lineno}")
                for band,cell in zip(BANDS,values):
                    v=float(cell.strip())
                    if not 0<=v<=1:
                        raise ValueError(f"Unexpected historical ratio at line {lineno}")
                    key=(subject.group(1),CONDITIONS[match.group(1)],channel,band)
                    if key in seen:raise ValueError(f"Duplicate manuscript cell {key}")
                    seen.add(key)
                    rows.append(dict(zip(KEYS,key),manuscript_value=v,manuscript_line=lineno))
    if not rows:raise ValueError("No captioned Hurst result tables found")
    return rows


def compare_band_rows(manuscript,workbook,tolerance=.0001):
    """Return every keyed comparison; fail if coverage differs or duplicates exist."""
    def keyed(rows):
        result={}
        for row in rows:
            key=tuple(str(row[k]) for k in KEYS)
            if key in result:raise ValueError(f"Duplicate cell {key}")
            result[key]=row
        return result
    a,b=keyed(manuscript),keyed(workbook)
    if set(a)!=set(b):raise ValueError("Manuscript and workbook keys differ")
    result=[]
    for k in sorted(a):
        x,y=a[k],b[k]
        diff=float(x["manuscript_value"])-float(y["value"])
        result.append(dict(**x,workbook_value=float(y["value"]),workbook_source=y["source"],
                           workbook_sheet=y["source_sheet"],workbook_row=y["source_row"],
                           manuscript_minus_workbook=diff,discrepancy=abs(diff)>tolerance))
    return result
