"""GAIA+ ontology agent (condition P2 = B2 with this agent). Same interface/provenance as OntologicoAgent."""
import re
from gaia import agents as A
from gaia.textutil import clean

_SPEC = re.compile(r'\b(\d+|left|right|upper|lower|anterior|posterior|proximal|distal|first|second|third|fourth|fifth|'
                   r'cusp|apex|crown|root|enamel|dentine|pulp|shaft|epiphysis|diaphysis|canal|ligament|membrane|process|foramen)\b')

def _parts(text):
    t = clean(text)
    out = [t]
    m = re.match(r'^\s*(.*?)\s*\((.*?)\)\s*$', t)
    if m:
        out += [p for p in (m.group(1), m.group(2)) if p.strip()]
    return list(dict.fromkeys(p.strip() for p in out if p and p.strip()))

def unsupported_specificity(label, *texts):
    support = ' '.join(t.casefold() for t in texts if t)
    return [w for w in _SPEC.findall(label.casefold()) if w not in support]

class OntologicoPlus(A.OntologicoAgent):
    name = 'ontologico'
    def _llm(self, ctx, onto, texts):
        result, rewritten = {}, {}
        bs = getattr(ctx.llm, 'batch_size', 10)
        for chunk in A._chunks(texts, bs):
            payload = [{'i': i, 'text': t} for i, t in enumerate(chunk)]
            header = ('Rewrite each tissue/material description as an equivalent standard English anatomical term. '
                      'Descriptions come from ancient DNA sample metadata and may be written in any language; translate faithfully. '
                      'Name the whole structure that is described; never replace it by one of its parts or regions. '
                      'Preserve anatomical specificity. Do not simplify multiple structures. Do not infer a more specific structure. '
                      'Use null if uncertain.')
            ans = A._answers(A._request(ctx, A._items_prompt(header, payload, '{"results": [{"i": <int>, "term_en": <string or null>}]}')), len(chunk))
            for i, a in ans.items():
                v = a.get('term_en')
                if isinstance(v, str) and v.strip(): rewritten[chunk[i]] = v.strip()
        to_choose = []
        for text in texts:
            if onto.is_ambiguous(text) or A._complex_anatomy(text): continue
            en = rewritten.get(text)
            tid = onto.exact(en) if en else None
            if tid and onto.has(tid) and not unsupported_specificity(onto.label(tid), text):
                result[text] = (tid, 'llm', 'LLM_REWRITE_EXACT', f"Reescrito como '{en}' e encontrado na ontologia local."); continue
            cands = {}
            queries = _parts(text) + (_parts(en) if en else [])
            for q in queries:                      # exact label/synonym hits first
                for cid in onto.exact_matches(q): cands.setdefault(cid, onto.label(cid))
            for q in queries:
                for cid, label, _ in onto.candidates(q, k=5): cands.setdefault(cid, label)
            cands = dict(list(cands.items())[:15])
            if cands: to_choose.append((text, en, cands))
        for chunk in A._chunks(to_choose, bs):
            payload = [{'i': i, 'text': t, 'candidates': [{'id': c, 'label': l} for c, l in cs.items()]} for i, (t, _, cs) in enumerate(chunk)]
            header = ('Each description names the skeletal element or tissue sampled for ancient DNA. '
                      'Choose the candidate that denotes that sampled element at exactly the specificity stated. '
                      'Do not choose a part, region, numbered or lateral variant that the description does not state. '
                      'Choose only from the given candidates. Return null if no candidate is equivalent.')
            ans = A._answers(A._request(ctx, A._items_prompt(header, payload, '{"results": [{"i": <int>, "id": <candidate id or null>}]}')), len(chunk))
            for i, (text, en, cs) in enumerate(chunk):
                cid = ans.get(i, {}).get('id')
                if isinstance(cid, str) and cid in cs and onto.has(cid):
                    if unsupported_specificity(cs[cid], text):      # deterministic guard -> abstain
                        continue
                    result[text] = (cid, 'llm', 'LLM_CHOOSE', 'Candidato sugerido pelo LLM; requer confirmação humana.')
        return result
