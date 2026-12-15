"""Read cell values and formulas from an .xlsx workbook with the standard library only."""
import re
import zipfile
import xml.etree.ElementTree as ET

MAIN = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
RELATION = '{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id'


def _text(node):
    return ''.join(part.text or '' for part in node.iter(MAIN + 't'))


def read_sheet(path, name):
    """Return {cell: (value, formula)} for one sheet; numbers as float, text as str."""
    with zipfile.ZipFile(path) as archive:
        names = archive.namelist()
        shared = ([_text(item) for item in ET.fromstring(archive.read('xl/sharedStrings.xml')).findall(MAIN + 'si')]
                  if 'xl/sharedStrings.xml' in names else [])
        relations = {item.get('Id'): item.get('Target') for item in ET.fromstring(archive.read('xl/_rels/workbook.xml.rels'))}
        sheets = ET.fromstring(archive.read('xl/workbook.xml')).find(MAIN + 'sheets')
        target = next((relations[sheet.get(RELATION)] for sheet in sheets if sheet.get('name') == name), None)
        if target is None:
            raise KeyError(f'{path} has no sheet named {name!r}')
        target = target.lstrip('/')
        target = target if target.startswith('xl/') else 'xl/' + target
        cells = {}
        for cell in ET.fromstring(archive.read(target)).iter(MAIN + 'c'):
            value, formula = cell.find(MAIN + 'v'), cell.find(MAIN + 'f')
            if value is None:
                continue
            kind = cell.get('t')
            text = shared[int(value.text)] if kind == 's' else value.text
            if kind not in ('s', 'str', 'inlineStr', 'b', 'e'):
                text = float(text)
            cells[cell.get('r')] = (text, formula.text if formula is not None else None)
        return cells


def split(reference):
    """'H12' -> ('H', 12)."""
    column, row = re.fullmatch(r'([A-Z]+)(\d+)', reference).groups()
    return column, int(row)
