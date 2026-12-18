"""
Drug class (targeted / cytotoxic / other) from DrugBank ATC codes, shared by the O'Neil and NCI ALMANAC mapping scripts.

Rule: any cytotoxic code (L01A-D, L01XA) -> cytotoxic; else any targeted code (L01E, L01F, L01XC/XE/XG/XH/XK, L02) -> targeted;
else other. Each screen sets drugs with an uninformative code by hand.
"""
import xml.etree.ElementTree as et

cytotoxic_atc = ('L01A', 'L01B', 'L01C', 'L01D', 'L01XA')
targeted_atc = ('L01E', 'L01F', 'L01XE', 'L01XC', 'L01XG', 'L01XH', 'L01XK', 'L02')


def atc_codes(xml_path, dbids):
    """DrugBank ID -> ';'-joined ATC codes, streamed from the full DrugBank XML (about a minute)"""
    ns = '{http://www.drugbank.ca}'
    out, depth = {}, 0
    for ev, el in et.iterparse(xml_path, events=('start', 'end')):
        if el.tag != ns + 'drug':
            continue
        if ev == 'start':
            depth += 1
            continue
        depth -= 1
        if depth == 0:                                  #top-level drug record
            ids = [e.text for e in el.findall(ns + 'drugbank-id') if e.get('primary') == 'true']
            if ids and ids[0] in dbids:
                out[ids[0]] = ';'.join(a.get('code') for a in el.findall(ns + 'atc-codes/' + ns + 'atc-code'))
            el.clear()
    return out


def atc_class(codes):
    cs = [c for c in codes.split(';') if c.startswith(('L01', 'L02'))]
    if any(c.startswith(cytotoxic_atc) for c in cs):
        return 'cytotoxic'
    if any(c.startswith(targeted_atc) for c in cs):
        return 'targeted'
    return 'other'


def class_table(drug_to_dbid, atc, manual_class):
    """one row per drug: drug_name, DBID, ATC_code, stratum, notes ('ATC rule' or 'manual: <reason>')"""
    rows = []
    for d, dbid in drug_to_dbid.items():
        code = atc.get(dbid, '')
        if d in manual_class:
            cls, note = manual_class[d][0], 'manual: ' + manual_class[d][1]
        else:
            cls, note = atc_class(code), 'ATC rule'
        rows.append(dict(drug_name=d, DBID=dbid, ATC_code=code, stratum=cls, notes=note))
    return rows
