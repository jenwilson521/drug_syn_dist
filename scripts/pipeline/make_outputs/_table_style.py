"""10/07/2026 - shared openpyxl styling for the supplementary tables (Arial 9, header fill, borders, number formats)."""
from openpyxl.styles import Font, Alignment, Border, Side, PatternFill
from openpyxl.utils import get_column_letter

f = lambda **k: Font(name='Arial', size=9, **k)
thin = Side(style='thin', color='000000'); hair = Side(style='hair', color='999999')
dirs = ['T1_to_T2', 'T2_to_T1', 'T1_to_N2', 'T2_to_N1', 'N1_to_N2', 'N2_to_N1']
alphas = [0.06, 0.15, 0.3, 0.45, 0.6, 0.75]
order = ['%s@%s' % (d, a) for d in dirs for a in alphas] + ['ASP_targs', 'ASP_nbhd']
ref = 'T2_to_N1@0.75'
strata = [('all', 'All combinations'), ('class', 'Drug-class combinations (tt + ct + cc)'), ('tt', 'Targeted x targeted'),
          ('ct', 'Cytotoxic x targeted'), ('cc', 'Cytotoxic x cytotoxic'), ('other', 'Other (pair with an ATC-other drug)')]


def label(m):
    """(metric family, direction / set, alphaD) for a metric key"""
    if '@' in m:
        return 'Diffusion', m.split('@')[0].replace('_to_', '→'), float(m.split('@')[1])
    return 'Average shortest path', 'Targets' if m == 'ASP_targs' else 'Neighborhood', None


def title_rows(ws, title, note, last_col, height=52):
    ws['A1'] = title; ws['A1'].font = f(bold=True)
    ws['A2'] = note; ws['A2'].font = f(italic=True); ws['A2'].alignment = Alignment(wrap_text=True, vertical='top')
    ws.merge_cells('A2:%s2' % get_column_letter(last_col)); ws.row_dimensions[2].height = height
    ws.append([])


def header(ws, hdr, height=30):
    ws.append(hdr); hr = ws.max_row
    for c in range(1, len(hdr) + 1):
        cell = ws.cell(hr, c); cell.font = f(bold=True); cell.alignment = Alignment(horizontal='center', vertical='center', wrap_text=True)
        cell.border = Border(top=thin, bottom=thin); cell.fill = PatternFill('solid', fgColor='EEF2F7')
    ws.row_dimensions[hr].height = height
    return hr


def widths(ws, ws_):
    for c, w in enumerate(ws_, 1):
        ws.column_dimensions[get_column_letter(c)].width = w
