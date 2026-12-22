import unittest
from eegstudy.historical_reconciliation import manuscript_band_rows,compare_band_rows

TABLE=r'''
\begin{table}[H]
\multicolumn{5}{|c|}{\textbf{Canal C3}} \\
Sedado & 0.7517 & 0.5923 & 0.5341 & 0.5070 \\
\caption{Exponentes de Hurst sujeto 1033}
\end{table}
'''
class ReconciliationTests(unittest.TestCase):
    def test_keyed_comparison(self):
        rows=manuscript_band_rows(TABLE)
        self.assertEqual(len(rows),4);self.assertEqual(rows[0]["condition"],"SED")
        workbook=[dict(**{k:r[k] for k in ("subject","channel","condition","band")},
                       value=r["manuscript_value"]+.00004,source="example.xlsx",source_sheet="1033",source_row=i+2) for i,r in enumerate(rows)]
        workbook[2]["value"]+=.01
        results=compare_band_rows(rows,workbook[::-1])
        self.assertEqual(sum(r["discrepancy"] for r in results),1)
        self.assertEqual(next(r for r in results if r["discrepancy"])["band"],"alpha")
        with self.assertRaises(ValueError):compare_band_rows(rows,workbook[:-1])
    def test_duplicate_rejected(self):
        with self.assertRaises(ValueError):manuscript_band_rows(TABLE+TABLE)
if __name__=="__main__":unittest.main()
