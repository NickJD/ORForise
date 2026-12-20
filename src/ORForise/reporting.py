"""Reproducible comparison reports for both modern and legacy CLIs."""

from __future__ import annotations

import csv
import hashlib
import json
from collections import defaultdict
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, Mapping

from . import __version__
from .io import feature_sequence
from .matching import MatchPolicy
from .metrics import Comparison, compare_features
from .model import Feature


def file_sha256(path: str | Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def compare_by_contig(
    references: Iterable[Feature], predictions: Iterable[Feature], sequences: Mapping[str, str],
    policy: MatchPolicy, short_orf_length: int = 100, translation_table: int = 11,
) -> dict[str, Comparison]:
    ref_by_seq: dict[str, list[Feature]] = defaultdict(list)
    pred_by_seq: dict[str, list[Feature]] = defaultdict(list)
    for feature in references:
        ref_by_seq[feature.seqid].append(feature)
    for feature in predictions:
        pred_by_seq[feature.seqid].append(feature)
    seqids = list(sequences)
    seqids.extend(sorted((set(ref_by_seq) | set(pred_by_seq)) - set(seqids)))
    return {
        seqid: compare_features(
            ref_by_seq[seqid], pred_by_seq[seqid], policy=policy,
            sequences={seqid: sequences[seqid]} if seqid in sequences else None,
            short_orf_length=short_orf_length,
            translation_table=translation_table,
        )
        for seqid in seqids
    }


def _display(value: object) -> object:
    if value is None:
        return "NA"
    if isinstance(value, float):
        return f"{value:.8g}"
    if isinstance(value, (dict, list)):
        return json.dumps(value, sort_keys=True, separators=(",", ":"))
    return value


def _feature_label(feature: Feature) -> str:
    identifier = feature.id or "(no ID)"
    if feature.segments:
        locations = ",".join(f"{start}-{end}" for start, end, _phase in feature.segments)
    else:
        locations = f"{feature.start}-{feature.end}"
    return f"{identifier} [{locations}:{feature.strand}; phase={feature.phase}]"


def _write_dashboard(path: Path, comparisons: Mapping[str, Comparison], overall: Comparison, manifest: dict[str, object]) -> None:
    """Write a self-contained, offline HTML report from the exact report metrics."""
    contigs: list[dict[str, object]] = []
    events: list[dict[str, object]] = []
    for seqid, comparison in comparisons.items():
        contigs.append({"seqid": seqid, "metrics": comparison.metrics})
        matched_refs = {match.reference_index for match in comparison.matches}
        matched_preds = {match.prediction_index for match in comparison.matches}
        for match in comparison.matches:
            ref = comparison.references[match.reference_index]
            pred = comparison.predictions[match.prediction_index]
            events.append({
                "seqid": seqid,
                "status": "exact" if match.exact_coordinates and match.same_strand and match.same_frame else "partial",
                "reference": _feature_label(ref), "prediction": _feature_label(pred),
                "tool": pred.tool or pred.source, "overlap_nt": match.overlap,
                "reference_length_nt": ref.length, "prediction_length_nt": pred.length,
                "length_delta_nt": pred.length - ref.length,
                "reference_type": ref.type, "prediction_type": pred.type,
                "reference_coverage": match.reference_coverage,
                "prediction_coverage": match.prediction_coverage,
                "jaccard": match.jaccard,
                "same_strand": match.same_strand, "same_frame": match.same_frame,
                "strand_relationship": "unknown" if ref.strand not in {"+", "-"} or pred.strand not in {"+", "-"} else "same" if ref.strand == pred.strand else "opposite",
                "frame_relationship": "unknown" if ref.frame() is None or pred.frame() is None else "same" if ref.frame() == pred.frame() else "different",
            })
        for index, ref in enumerate(comparison.references):
            if index not in matched_refs:
                events.append({"seqid": seqid, "status": "missed", "reference": _feature_label(ref), "prediction": "", "tool": "", "overlap_nt": None, "reference_length_nt": ref.length, "prediction_length_nt": None, "length_delta_nt": None, "reference_type": ref.type, "prediction_type": "", "reference_coverage": None, "prediction_coverage": None, "jaccard": None, "same_strand": None, "same_frame": None, "strand_relationship": "unpaired", "frame_relationship": "unpaired"})
        for index, pred in enumerate(comparison.predictions):
            if index not in matched_preds:
                events.append({"seqid": seqid, "status": "unmatched", "reference": "", "prediction": _feature_label(pred), "tool": pred.tool or pred.source, "overlap_nt": None, "reference_length_nt": None, "prediction_length_nt": pred.length, "length_delta_nt": None, "reference_type": "", "prediction_type": pred.type, "reference_coverage": None, "prediction_coverage": None, "jaccard": None, "same_strand": None, "same_frame": None, "strand_relationship": "unpaired", "frame_relationship": "unpaired"})

    payload = {"contigs": contigs, "events": events, "overall": overall.metrics, "manifest": manifest}
    # JSON embedded in a script element must not contain literal HTML delimiters.
    embedded = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    embedded = embedded.replace("&", "\\u0026").replace("<", "\\u003c").replace(">", "\\u003e")
    html = r'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>ORForise comparison dashboard</title><style>
:root{color-scheme:light;--ink:#17232d;--muted:#5b6975;--line:#d6dee4;--panel:#fff;--bg:#f3f6f8;--blue:#176b87;--green:#27845c;--amber:#c37b16;--red:#b44444}*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);font:15px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif}header{background:#153b4b;color:#fff;padding:1.4rem max(1rem,calc((100vw - 1440px)/2))}header h1{margin:0;font-size:1.55rem}header p{margin:.35rem 0 0;color:#d3e5ec}.wrap{max-width:1440px;margin:auto;padding:1rem}.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(155px,1fr));gap:.7rem}.card,section{background:var(--panel);border:1px solid var(--line);border-radius:9px}.card{padding:.85rem}.card small{display:block;color:var(--muted)}.card strong{font-size:1.35rem}.grid{display:grid;grid-template-columns:1fr 1fr;gap:1rem;margin-top:1rem}section{padding:1rem;min-width:0}section.wide{grid-column:1/-1}h2{font-size:1.12rem;margin:0 0 .65rem}h3{font-size:1rem;margin:.7rem 0 .35rem}.controls{display:flex;flex-wrap:wrap;gap:.55rem;align-items:center;margin:.5rem 0 .8rem}input,select,button{font:inherit;border:1px solid #aebbc4;border-radius:5px;padding:.42rem .55rem;background:#fff;color:var(--ink)}input[type=search]{min-width:220px}button{cursor:pointer}button:hover{background:#eaf2f5}button:disabled{opacity:.5;cursor:default}.table-wrap{overflow:auto;max-height:520px;border:1px solid var(--line);border-radius:6px}table{border-collapse:collapse;width:100%;font-size:.86rem}th,td{padding:.48rem .55rem;text-align:left;border-bottom:1px solid #e5eaed;white-space:nowrap}th{position:sticky;top:0;background:#edf3f6;z-index:1}tbody tr{cursor:pointer}tbody tr:hover,tbody tr.selected{background:#e3f2f7}td.num{text-align:right;font-variant-numeric:tabular-nums}.pill{border-radius:99px;padding:.12rem .48rem;background:#edf1f3}.exact{color:var(--green)}.partial{color:var(--amber)}.missed,.unmatched{color:var(--red)}svg{display:block;width:100%;height:300px;overflow:visible}.legend{font-size:.82rem;color:var(--muted)}.legend-key{display:flex;flex-wrap:wrap;gap:.45rem 1rem;margin:.45rem 0}.legend-key span{display:inline-flex;align-items:center;gap:.35rem}.swatch{display:inline-block;width:.75rem;height:.75rem;border-radius:2px}.meta{font-size:.82rem;color:var(--muted);overflow-wrap:anywhere;white-space:pre-wrap}#detail{min-height:3.8rem;background:#f6f8f9;border-radius:5px;padding:.65rem;overflow-wrap:anywhere;color:var(--muted)}.pagination{display:flex;gap:.5rem;align-items:center;margin-top:.6rem}.hint{color:var(--muted);font-size:.82rem}.empty{padding:1rem;color:var(--muted)}.print-only{display:none}@media(max-width:850px){.grid{grid-template-columns:1fr}.grid .wide{grid-column:auto}}@page{size:A4 landscape;margin:10mm}@media print{body{background:white;font-size:9pt}.wrap{max-width:none;padding:0}.grid{display:block;margin:0}.grid>section{margin:0 0 6mm;border-radius:0;break-inside:auto}.grid>section:not(.wide){display:inline-block;width:100%;break-inside:avoid-page;page-break-inside:avoid}#featureAudit{break-before:page;page-break-before:always}section h2{break-after:avoid;page-break-after:avoid}.print-only{display:block!important}.controls,button{display:none!important}.table-wrap{max-height:none;overflow:visible;border:0}table{width:100%;table-layout:fixed;font-size:6.5pt}th,td{white-space:normal;overflow-wrap:anywhere;padding:2.5pt}thead{display:table-header-group}tr{break-inside:avoid}th{position:static}.cards{grid-template-columns:repeat(6,1fr);gap:2mm}.card{padding:2mm}.card strong{font-size:11pt}svg{max-height:65mm;break-inside:avoid}.meta{font-size:6.5pt}}
</style></head><body><header><h1>ORForise comparison dashboard</h1><p id="subtitle">Interactive, offline report. Source metrics are also available in metrics.json and metrics.tsv.</p></header><main class="wrap">
<h2 class="print-only">Run summary</h2><div class="cards" id="cards"></div><div class="grid">
<section><h2>Match outcomes by contig</h2><div class="controls"><label for="outcomeContig">Contig</label><select id="outcomeContig"><option value="__all__">All contigs</option></select></div><svg id="outcomeChart" role="img" aria-label="Stacked bar chart of exact, partial, missed and unmatched features"></svg><div class="legend-key" aria-label="Match outcome legend"><span><i class="swatch" style="background:#27845c"></i>Exact</span><span><i class="swatch" style="background:#c37b16"></i>Partial</span><span><i class="swatch" style="background:#b44444"></i>Missed reference</span><span><i class="swatch" style="background:#7a536f"></i>Unmatched prediction</span></div><div class="legend">Bar widths are normalized within each contig; labels show counts. “All contigs” displays the first 24. Exact/partial are match-pair counts; missed/unmatched are feature counts. Under many-to-one assignment, one feature may occur in multiple pairs.</div></section>
<section><h2>Metric by contig</h2><div class="controls"><label for="metricSelect">Metric</label><select id="metricSelect"></select><label for="metricContig">Contig</label><select id="metricContig"><option value="__all__">All contigs</option></select></div><svg id="metricChart" role="img" aria-label="Selectable metric bar chart by contig"></svg><div class="hint">Null/undefined values are omitted; rates use fractions from 0 to 1. “All contigs” displays the first 18; select a contig for its own value.</div></section>
<section><h2>Matched-feature coverage distribution</h2><div class="controls"><label for="coverageContig">Contig</label><select id="coverageContig"><option value="__all__">All contigs</option></select></div><svg id="coverageChart" role="img" aria-label="Reference and prediction coverage histograms"></svg><div class="hint">Coverage fractions are grouped in fixed 10% bins; matched pairs only. Pair-weighted, so many-to-one matches may repeat a prediction.</div></section>
<section><h2>Matched-feature length differences</h2><div class="controls"><label for="lengthContig">Contig</label><select id="lengthContig"><option value="__all__">All contigs</option></select><label for="lengthStatus">Pairs</label><select id="lengthStatus"><option value="all">All matched pairs</option><option value="exact">Exact</option><option value="partial">Partial</option></select></div><svg id="lengthChart" role="img" aria-label="Distribution of prediction minus reference feature lengths"></svg><div class="hint">Prediction length − reference length in nt; positive means longer predictions. Sparse distributions label each observed difference directly; larger distributions are grouped into bins with a red dashed zero marker.</div></section>
<section class="wide"><h2>Per-contig metrics</h2><div class="controls"><input id="contigSearch" type="search" placeholder="Filter contigs…" aria-label="Filter contigs"><label for="contigMetric">Highlight</label><select id="contigMetric"></select><span id="contigCount" class="hint"></span></div><div class="table-wrap"><table id="contigTable"><thead></thead><tbody></tbody></table></div></section>
<section class="wide" id="featureAudit"><h2>Feature-level audit table</h2><p class="hint">Matched pairs are shown individually; unmatched reference features and predictions are included as separate rows. Select a row to inspect its recorded values.</p><div class="controls"><label for="eventContig">Contig</label><select id="eventContig"><option value="__all__">All contigs</option></select><label for="eventStatus">Outcome</label><select id="eventStatus"><option value="__all__">All outcomes</option><option value="exact">Exact</option><option value="partial">Partial</option><option value="missed">Missed reference</option><option value="unmatched">Unmatched prediction</option></select><label for="strandFilter">Strand</label><select id="strandFilter"><option value="all">All</option><option value="same">Same known strand</option><option value="opposite">Opposite known strand</option><option value="unknown">Unknown strand</option><option value="unpaired">Unpaired event</option></select><label for="frameFilter">Frame</label><select id="frameFilter"><option value="all">All</option><option value="same">Same known frame</option><option value="different">Different known frame</option><option value="unknown">Unknown frame</option><option value="unpaired">Unpaired event</option></select><label for="minCoverage">Min ref. cov. (0–1)</label><input id="minCoverage" type="number" min="0" max="1" step="0.05" value="0" style="width:5rem"><label for="minPredCoverage">Min pred. cov. (0–1)</label><input id="minPredCoverage" type="number" min="0" max="1" step="0.05" value="0" style="width:5rem"><input id="eventSearch" type="search" placeholder="Filter IDs, coordinates, tool…" aria-label="Filter features"><button id="downloadCsv">Download filtered CSV</button><span id="eventCount" class="hint"></span></div><div class="table-wrap"><table id="eventTable"><thead><tr><th>Contig</th><th>Outcome</th><th>Reference feature</th><th>Prediction feature</th><th>Tool</th><th>Ref nt</th><th>Pred nt</th><th>Δ nt</th><th>Overlap nt</th><th>Ref. cov.</th><th>Pred. cov.</th><th>Strand relation</th><th>Frame relation</th></tr></thead><tbody></tbody></table></div><div class="pagination"><button id="prevPage">Previous</button><span id="pageLabel" class="hint"></span><button id="nextPage">Next</button></div><p class="print-only">This printed report includes only the currently displayed page of the feature-level audit table. Use the interactive dashboard's filtered CSV export to obtain every event matching the selected filters.</p><h3>Selected row</h3><div id="detail" aria-live="polite">Select a table row to inspect its full values.</div></section>
<section class="wide"><h2>Run provenance and definitions</h2><div id="provenance" class="meta"></div><details><summary>Metric interpretation and limitations</summary><ul><li>Precision and recall are feature-level metrics under the selected match policy; nucleotide metrics count unioned genomic bases.</li><li>Exact/partial chart and table records are match pairs. In many-to-one mode, a feature may appear in more than one pair.</li><li>Coverage is reported as a fraction in the interactive filter and as a percentage in the table.</li><li>CDS terminal-codon checks do not prove internal ORF completeness. Sequence extraction failures are reported separately.</li><li>Contigs are compared by exact sequence identifier. Circular-origin-spanning coordinates are not inferred.</li></ul></details></section></div></main>
<script>const DATA=__DATA__;
const $=id=>document.getElementById(id), contigs=DATA.contigs, events=DATA.events;
const pct=v=>v==null?'NA':(100*v).toFixed(2)+'%', fmt=v=>v==null?'NA':typeof v==='number'?new Intl.NumberFormat(undefined,{maximumFractionDigits:4}).format(v):String(v);
const esc=s=>String(s??'');
const metricKeys=Object.keys(DATA.overall).filter(k=>typeof DATA.overall[k]==='number'&&Number.isFinite(DATA.overall[k])).sort();
const defaults=['prediction_precision','reference_recall','f1','exact_matches','missed_reference_features','unmatched_prediction_features','stranded_nucleotide_precision','stranded_nucleotide_recall'];
function options(sel,keys,label){sel.innerHTML='';keys.forEach(k=>{const o=document.createElement('option');o.value=k;o.textContent=label?label(k):k;sel.append(o)})}
function makeContigOptions(id){const s=$(id);contigs.forEach(c=>{const o=document.createElement('option');o.value=c.seqid;o.textContent=c.seqid;s.append(o)})}
function counts(rows){const c={exact:0,partial:0,missed:0,unmatched:0};rows.forEach(r=>c[r.status]++);return c}
function metricLabel(k){return k.replaceAll('_',' ')}
function addText(parent,tag,text,attrs={}){const n=document.createElementNS('http://www.w3.org/2000/svg',tag);Object.entries(attrs).forEach(([k,v])=>n.setAttribute(k,v));n.textContent=text;parent.append(n);return n}
function drawOutcome(){const svg=$('outcomeChart');svg.replaceChildren();const chosen=$('outcomeContig').value;let rows=contigs.filter(c=>chosen==='__all__'||c.seqid===chosen);if(chosen==='__all__'&&rows.length>24)rows=rows.slice(0,24);const W=700,H=300,left=145,right=15,top=10,rowH=Math.max(24,Math.min(34,(H-top-20)/Math.max(rows.length,1))),barW=W-left-right;svg.setAttribute('viewBox',`0 0 ${W} ${H}`);const keys=['exact','partial','missed','unmatched'],colors={exact:'#27845c',partial:'#c37b16',missed:'#b44444',unmatched:'#7a536f'};rows.forEach((c,i)=>{const y=top+i*rowH,cs=counts(events.filter(e=>e.seqid===c.seqid)),total=keys.reduce((a,k)=>a+cs[k],0)||1;addText(svg,'text',c.seqid,{x:left-8,y:y+rowH*.68,'text-anchor':'end','font-size':'11',fill:'#35434d'});let x=left;keys.forEach(k=>{const width=barW*cs[k]/total;if(width>0){addText(svg,'rect','',{x,y:y+3,width,height:rowH-7,fill:colors[k],rx:2});if(width>35)addText(svg,'text',String(cs[k]),{x:x+width/2,y:y+rowH*.68,'text-anchor':'middle','font-size':'10',fill:'#fff'})}x+=width});});if(!rows.length)addText(svg,'text','No contigs',{x:20,y:30,fill:'#5b6975'});}
function drawMetric(){const svg=$('metricChart');svg.replaceChildren();const key=$('metricSelect').value, chosen=$('metricContig').value;let rows=contigs.filter(c=>chosen==='__all__'||c.seqid===chosen).map(c=>({name:c.seqid,v:c.metrics[key]})).filter(x=>typeof x.v==='number'&&Number.isFinite(x.v));if(chosen==='__all__'&&rows.length>18)rows=rows.slice(0,18);const W=700,H=300,L=145,R=22,T=12,rowH=Math.max(25,Math.min(38,(H-T-16)/Math.max(rows.length,1))),max=Math.max(...rows.map(r=>Math.abs(r.v)),1e-12);svg.setAttribute('viewBox',`0 0 ${W} ${H}`);rows.forEach((r,i)=>{const y=T+i*rowH,w=(W-L-R)*Math.abs(r.v)/max;addText(svg,'text',r.name,{x:L-8,y:y+rowH*.68,'text-anchor':'end','font-size':'11',fill:'#35434d'});addText(svg,'rect','',{x:L,y:y+4,width:w,height:rowH-8,fill:'#176b87',rx:3});addText(svg,'text',fmt(r.v),{x:Math.min(L+w+5,W-4),y:y+rowH*.68,'font-size':'10',fill:'#35434d'});});if(!rows.length)addText(svg,'text','No numeric values for this metric',{x:20,y:30,fill:'#5b6975'});}
function drawCoverage(){const svg=$('coverageChart');svg.replaceChildren();const seq=$('coverageContig').value,rows=events.filter(e=>(seq==='__all__'||e.seqid===seq)&&e.status!=='missed'&&e.status!=='unmatched'),bins=Array.from({length:10},()=>[0,0]);rows.forEach(e=>{if(e.reference_coverage!=null)bins[Math.min(9,Math.floor(e.reference_coverage*10))][0]++;if(e.prediction_coverage!=null)bins[Math.min(9,Math.floor(e.prediction_coverage*10))][1]++});const W=700,H=300,L=45,R=15,T=42,B=40,max=Math.max(1,...bins.flat());svg.setAttribute('viewBox',`0 0 ${W} ${H}`);for(let i=0;i<10;i++){const x=L+i*(W-L-R)/10,bw=(W-L-R)/10*.36;[['#176b87',bins[i][0],x],['#c37b16',bins[i][1],x+bw+2]].forEach(([color,value,bx])=>{const h=(H-T-B)*value/max;addText(svg,'rect','',{x:bx,y:H-B-h,width:bw,height:h,fill:color,rx:2});if(value)addText(svg,'text',String(value),{x:bx+bw/2,y:H-B-h-3,'text-anchor':'middle','font-size':'9',fill:'#35434d'})});addText(svg,'text',`${i*10}–${(i+1)*10}%`,{x:x+bw,y:H-15,'text-anchor':'middle','font-size':'9',fill:'#5b6975'})}addText(svg,'text','Reference',{x:W-155,y:15,'font-size':'10',fill:'#176b87'});addText(svg,'text','Prediction',{x:W-75,y:15,'font-size':'10',fill:'#c37b16'});addText(svg,'text',`Matched pairs: ${rows.length}`,{x:L,y:15,'font-size':'10',fill:'#35434d'});}
function drawLength(){const svg=$('lengthChart');svg.replaceChildren();const seq=$('lengthContig').value,kind=$('lengthStatus').value,values=events.filter(e=>(seq==='__all__'||e.seqid===seq)&&(kind==='all'||e.status===kind)&&(e.status==='exact'||e.status==='partial')).map(e=>e.length_delta_nt).filter(Number.isFinite);const W=700,H=300,L=45,R=15,T=42,B=48,bins=20;svg.setAttribute('viewBox',`0 0 ${W} ${H}`);if(!values.length){addText(svg,'text','No matched pairs for this selection',{x:20,y:30,fill:'#5b6975'});return}const sorted=[...values].sort((a,b)=>a-b),middle=Math.floor(sorted.length/2),med=sorted.length%2?sorted[middle]:(sorted[middle-1]+sorted[middle])/2,unique=[...new Set(sorted)];if(unique.length<=bins){const counts=unique.map(v=>sorted.filter(x=>x===v).length),max=Math.max(...counts,1),slot=(W-L-R)/unique.length;unique.forEach((v,i)=>{const h=(H-T-B)*counts[i]/max,x=L+i*slot;addText(svg,'rect','',{x:x+Math.max(1,slot*.12),y:H-B-h,width:Math.max(2,slot*.76),height:h,fill:'#176b87',rx:2});if(counts[i])addText(svg,'text',String(counts[i]),{x:x+slot/2,y:H-B-h-3,'text-anchor':'middle','font-size':'9',fill:'#35434d'});addText(svg,'text',fmt(v),{x:x+slot/2,y:H-15,'text-anchor':'middle','font-size':'9',fill:'#5b6975'})});addText(svg,'text',`n=${values.length}; median=${fmt(med)} nt; distinct differences=${unique.length}`,{x:L,y:15,'font-size':'10',fill:'#35434d'});return}let lo=sorted[Math.floor((sorted.length-1)*.025)],hi=sorted[Math.ceil((sorted.length-1)*.975)];const counts=Array.from({length:bins},()=>0);if(lo===hi){const centre=lo,tailValues=sorted.filter(v=>v!==centre),tailSpan=tailValues.length?Math.max(...tailValues.map(v=>Math.abs(v-centre))):1;lo=centre-tailSpan;hi=centre+tailSpan;const centreIndex=Math.max(0,Math.min(bins-1,Math.floor((centre-lo)/(hi-lo)*bins)));counts[centreIndex]=sorted.length-tailValues.length;tailValues.forEach(v=>counts[Math.max(0,Math.min(bins-1,Math.floor((v-lo)/(hi-lo)*bins)))]++)}else{values.forEach(v=>counts[Math.max(0,Math.min(bins-1,Math.floor((v-lo)/(hi-lo)*bins)))]++)}const max=Math.max(...counts,1),slot=(W-L-R)/bins;counts.forEach((n,i)=>{const h=(H-T-B)*n/max,x=L+i*slot;addText(svg,'rect','',{x:x+1,y:H-B-h,width:slot-2,height:h,fill:'#176b87',rx:2});if(n)addText(svg,'text',String(n),{x:x+slot/2,y:H-B-h-3,'text-anchor':'middle','font-size':'9',fill:'#35434d'})});if(lo<=0&&hi>=0){const zeroX=L+(0-lo)/(hi-lo)*(W-L-R);addText(svg,'line','',{x1:zeroX,x2:zeroX,y1:T+16,y2:H-B,stroke:'#b44444','stroke-dasharray':'4 3'})}addText(svg,'text',fmt(lo),{x:L,y:H-15,'font-size':'9',fill:'#5b6975'});addText(svg,'text',fmt(hi),{x:W-R,y:H-15,'text-anchor':'end','font-size':'9',fill:'#5b6975'});addText(svg,'text',`n=${values.length}; median=${fmt(med)} nt; displayed range ${fmt(lo)} to ${fmt(hi)} nt`,{x:L,y:15,'font-size':'10',fill:'#35434d'});}
const columns=['seqid','reference_features','prediction_features','detected_reference_features','exact_matches','partial_matches','missed_reference_features','unmatched_prediction_features','prediction_precision','reference_recall','f1','stranded_nucleotide_precision','stranded_nucleotide_recall'];
let contigSort='seqid',contigDesc=false;
function drawContigTable(){const q=$('contigSearch').value.toLowerCase(),key=$('contigMetric').value,head=$('contigTable').tHead;head.replaceChildren();const tr=document.createElement('tr');columns.forEach(k=>{const th=document.createElement('th');th.textContent=(k==='seqid'?'Contig':metricLabel(k))+(contigSort===k?(contigDesc?' ▼':' ▲'):'');th.tabIndex=0;th.style.cursor='pointer';th.title='Click to sort';const sort=()=>{if(contigSort===k)contigDesc=!contigDesc;else{contigSort=k;contigDesc=false}drawContigTable()};th.addEventListener('click',sort);th.addEventListener('keydown',e=>{if(e.key==='Enter')sort()});tr.append(th)});head.append(tr);const body=$('contigTable').tBodies[0];body.replaceChildren();const shown=contigs.filter(c=>c.seqid.toLowerCase().includes(q));shown.sort((a,b)=>{const av=contigSort==='seqid'?a.seqid:a.metrics[contigSort],bv=contigSort==='seqid'?b.seqid:b.metrics[contigSort],cmp=typeof av==='number'&&typeof bv==='number'?av-bv:String(av??'').localeCompare(String(bv??''));return contigDesc?-cmp:cmp});shown.forEach(c=>{const row=document.createElement('tr');row.tabIndex=0;columns.forEach(k=>{const td=document.createElement('td'),v=k==='seqid'?c.seqid:c.metrics[k];td.textContent=k.includes('precision')||k.includes('recall')||k==='f1'?pct(v):fmt(v);if(k!=='seqid')td.className='num';if(k===key)td.style.fontWeight='700';row.append(td)});row.addEventListener('click',()=>{document.querySelectorAll('#contigTable tr.selected').forEach(x=>x.classList.remove('selected'));row.classList.add('selected');$('outcomeContig').value=c.seqid;$('metricContig').value=c.seqid;$('coverageContig').value=c.seqid;$('lengthContig').value=c.seqid;$('eventContig').value=c.seqid;page=0;drawOutcome();drawMetric();drawCoverage();drawLength();drawEvents();$('detail').textContent=`Contig ${c.seqid}: ${JSON.stringify(c.metrics,null,2)}`});row.addEventListener('keydown',e=>{if(e.key==='Enter')row.click()});body.append(row)});$('contigCount').textContent=`${shown.length} / ${contigs.length} contigs`}
let page=0,pageSize=100,filteredEvents=[];
function drawEvents(){const q=$('eventSearch').value.toLowerCase(),seq=$('eventContig').value,status=$('eventStatus').value,min=Number($('minCoverage').value||0),minPred=Number($('minPredCoverage').value||0),strand=$('strandFilter').value,frame=$('frameFilter').value;filteredEvents=events.filter(e=>(seq==='__all__'||e.seqid===seq)&&(status==='__all__'||e.status===status)&&(e.reference_coverage==null?min===0:e.reference_coverage>=min)&&(e.prediction_coverage==null?minPred===0:e.prediction_coverage>=minPred)&&(strand==='all'||e.strand_relationship===strand)&&(frame==='all'||e.frame_relationship===frame)&&JSON.stringify(e).toLowerCase().includes(q));const pages=Math.max(1,Math.ceil(filteredEvents.length/pageSize));page=Math.min(page,pages-1);const body=$('eventTable').tBodies[0];body.replaceChildren();filteredEvents.slice(page*pageSize,(page+1)*pageSize).forEach(e=>{const tr=document.createElement('tr');tr.tabIndex=0;const vals=[e.seqid,e.status,e.reference,e.prediction,e.tool,fmt(e.reference_length_nt),fmt(e.prediction_length_nt),fmt(e.length_delta_nt),fmt(e.overlap_nt),pct(e.reference_coverage),pct(e.prediction_coverage),e.strand_relationship,e.frame_relationship];vals.forEach((v,i)=>{const td=document.createElement('td');td.textContent=v;if(i>=5)td.className='num';if(i===1)td.classList.add(e.status);tr.append(td)});const select=()=>{$('eventTable').querySelectorAll('tr.selected').forEach(x=>x.classList.remove('selected'));tr.classList.add('selected');$('detail').textContent=JSON.stringify(e,null,2)};tr.addEventListener('click',select);tr.addEventListener('keydown',ev=>{if(ev.key==='Enter')select()});body.append(tr)});$('eventCount').textContent=`${filteredEvents.length} events`;$('pageLabel').textContent=`Page ${page+1} of ${pages}`;$('prevPage').disabled=page===0;$('nextPage').disabled=page>=pages-1}
function downloadCsv(){const fields=['seqid','status','reference','prediction','tool','reference_type','prediction_type','reference_length_nt','prediction_length_nt','length_delta_nt','overlap_nt','reference_coverage','prediction_coverage','jaccard','same_strand','same_frame','strand_relationship','frame_relationship'];const quote=v=>'"'+String(v??'').replaceAll('"','""')+'"';const content=[fields.map(quote).join(','),...filteredEvents.map(e=>fields.map(k=>quote(e[k])).join(','))].join('\r\n');const url=URL.createObjectURL(new Blob([content],{type:'text/csv;charset=utf-8'}));const a=document.createElement('a');a.href=url;a.download='orforise_filtered_feature_audit.csv';a.click();setTimeout(()=>URL.revokeObjectURL(url),1000)}
function init(){const m=metricKeys.filter(k=>contigs.some(c=>typeof c.metrics[k]==='number'));options($('metricSelect'),m,metricLabel);options($('contigMetric'),defaults.filter(k=>metricKeys.includes(k)),metricLabel);if(m.includes('f1'))$('metricSelect').value='f1';['outcomeContig','metricContig','coverageContig','lengthContig','eventContig'].forEach(makeContigOptions);const o=DATA.overall;const cards=[['Reference features',o.reference_features],['Prediction features',o.prediction_features],['Prediction precision',pct(o.prediction_precision)],['Reference recall',pct(o.reference_recall)],['Feature F1',pct(o.f1)],['Exact matches',o.exact_matches],['Missed references',o.missed_reference_features],['Unmatched predictions',o.unmatched_prediction_features],['Stranded nt precision',pct(o.stranded_nucleotide_precision)],['Stranded nt recall',pct(o.stranded_nucleotide_recall)],['CDS terminal checks',o.complete_cds_with_canonical_start_and_stop],['Sequence extraction failures',o.sequence_extraction_failure_count]];$('cards').replaceChildren(...cards.map(([label,value])=>{const d=document.createElement('div');d.className='card';const sm=document.createElement('small');sm.textContent=label;const st=document.createElement('strong');st.textContent=fmt(value);d.append(sm,st);return d}));const man=DATA.manifest;$('subtitle').textContent=`ORForise ${man.orforise_version} · ${man.created_utc} · Translation table ${man.translation_table} · Coordinates ${man.coordinate_convention}`;$('provenance').textContent=JSON.stringify({command:man.command,match_policy:man.match_policy,short_orf_threshold_nt:man.short_orf_threshold_nt,translation_table:man.translation_table,coordinate_convention:man.coordinate_convention,inputs:man.inputs},null,2);drawOutcome();drawMetric();drawCoverage();drawLength();drawContigTable();drawEvents()}
['outcomeContig'].forEach(id=>$(id).addEventListener('change',drawOutcome));['metricSelect','metricContig'].forEach(id=>$(id).addEventListener('change',drawMetric));['coverageContig'].forEach(id=>$(id).addEventListener('change',drawCoverage));['lengthContig','lengthStatus'].forEach(id=>$(id).addEventListener('change',drawLength));$('contigMetric').addEventListener('change',drawContigTable);$('contigSearch').addEventListener('input',drawContigTable);['eventContig','eventStatus','eventSearch','minCoverage','minPredCoverage','strandFilter','frameFilter'].forEach(id=>$(id).addEventListener(id==='eventSearch'?'input':'change',()=>{page=0;drawEvents()}));$('prevPage').addEventListener('click',()=>{page--;drawEvents()});$('nextPage').addEventListener('click',()=>{page++;drawEvents()});$('downloadCsv').addEventListener('click',downloadCsv);init();</script></body></html>'''.replace("__DATA__", embedded)
    path.write_text(html, encoding="utf-8")


def write_comparison_report(
    comparisons: Mapping[str, Comparison], output_dir: str | Path, *, sequences: Mapping[str, str],
    policy: MatchPolicy, inputs: Mapping[str, str], command: list[str], output_format: str = "both",
    short_orf_length: int = 100, translation_table: int = 11,
) -> None:
    root = Path(output_dir)
    root.mkdir(parents=True, exist_ok=True)
    all_references = [feature for comparison in comparisons.values() for feature in comparison.references]
    all_predictions = [feature for comparison in comparisons.values() for feature in comparison.predictions]
    overall = compare_features(all_references, all_predictions, policy=policy, sequences=sequences, short_orf_length=short_orf_length, translation_table=translation_table)
    metric_names = sorted({key for comparison in [*comparisons.values(), overall] for key in comparison.metrics})
    rows = [{"seqid": seqid, **comparison.metrics} for seqid, comparison in comparisons.items()]
    rows.append({"seqid": "__overall__", **overall.metrics})
    if output_format in {"tsv", "both"}:
        with open(root / "metrics.tsv", "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=["seqid", *metric_names], delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            for row in rows:
                writer.writerow({key: _display(value) for key, value in row.items()})
        with open(root / "matches.tsv", "w", newline="", encoding="utf-8") as handle:
            fields = ["seqid", "reference", "prediction", "overlap_nt", "reference_coverage", "prediction_coverage", "jaccard", "exact"]
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            for seqid, comparison in comparisons.items():
                for match in comparison.matches:
                    reference, prediction = comparison.references[match.reference_index], comparison.predictions[match.prediction_index]
                    writer.writerow({
                        "seqid": seqid, "reference": reference.id or f"{reference.start}-{reference.end}:{reference.strand}",
                        "prediction": prediction.id or f"{prediction.start}-{prediction.end}:{prediction.strand}",
                        "overlap_nt": match.overlap, "reference_coverage": f"{match.reference_coverage:.8g}",
                        "prediction_coverage": f"{match.prediction_coverage:.8g}", "jaccard": f"{match.jaccard:.8g}",
                        "exact": str(match.exact_coordinates and match.same_strand and match.same_frame).lower(),
                    })
    if output_format in {"json", "both"}:
        with open(root / "metrics.json", "w", encoding="utf-8") as handle:
            payload = {seqid: result.to_dict() for seqid, result in comparisons.items()}
            payload["__overall__"] = {"metrics": overall.metrics}
            json.dump(payload, handle, indent=2, sort_keys=True)
            handle.write("\n")

    # Sequence evidence is written for direct auditability of each classification.
    # Records are keyed by identifier so a feature matched more than once (for
    # example a prediction detected against several references under the "many"
    # assignment policy) is emitted exactly once instead of as duplicate headers.
    fasta_groups: dict[str, dict[str, str]] = {name: {} for name in ("perfect_matches", "partial_matches", "missed_features", "unmatched_predictions")}
    for seqid, comparison in comparisons.items():
        matched_refs = {match.reference_index for match in comparison.matches}
        matched_preds = {match.prediction_index for match in comparison.matches}
        for match in comparison.matches:
            ref, pred = comparison.references[match.reference_index], comparison.predictions[match.prediction_index]
            group = "perfect_matches" if match.exact_coordinates and match.same_strand and match.same_frame else "partial_matches"
            if seqid in sequences:
                fasta_groups[group][f"{seqid}|reference:{ref.start}-{ref.end}:{ref.strand}"] = feature_sequence(ref, dict(sequences))
                fasta_groups[group][f"{seqid}|prediction:{pred.start}-{pred.end}:{pred.strand}"] = feature_sequence(pred, dict(sequences))
        if seqid in sequences:
            for index, ref in enumerate(comparison.references):
                if index not in matched_refs:
                    fasta_groups["missed_features"][f"{seqid}|reference:{ref.start}-{ref.end}:{ref.strand}"] = feature_sequence(ref, dict(sequences))
            for index, pred in enumerate(comparison.predictions):
                if index not in matched_preds:
                    fasta_groups["unmatched_predictions"][f"{seqid}|prediction:{pred.start}-{pred.end}:{pred.strand}"] = feature_sequence(pred, dict(sequences))
    for name, records in fasta_groups.items():
        with open(root / f"{name}.fasta", "w", encoding="utf-8") as handle:
            for identifier, sequence in records.items():
                handle.write(f">{identifier}\n")
                for start in range(0, len(sequence), 80):
                    handle.write(sequence[start:start + 80] + "\n")

    def portable_path(value: str) -> str:
        candidate = Path(value)
        # Keep useful caller-relative paths, but never embed a machine-specific
        # absolute path in a report intended to be shared with collaborators.
        return candidate.as_posix() if not candidate.is_absolute() else candidate.name

    portable_command = [
        Path(value).name if Path(value).is_absolute() else value
        for value in command
    ]
    manifest = {
        "orforise_version": __version__, "created_utc": datetime.now(timezone.utc).isoformat(),
        "command": portable_command, "match_policy": asdict(policy), "short_orf_threshold_nt": short_orf_length,
        "translation_table": translation_table,
        "coordinate_convention": "one-based closed", "empty_denominator": "null in JSON; NA in TSV",
        "inputs": {
            role: {"path": portable_path(path), "sha256": file_sha256(path)}
            for role, path in inputs.items() if path != "-" and Path(path).is_file()
        },
    }
    with open(root / "run_manifest.json", "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)
        handle.write("\n")
    _write_dashboard(root / "dashboard.html", comparisons, overall, manifest)
