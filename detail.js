// Detail rendering + locus graphic. Depends on globals from index.html.
const UCSC={hs1:"https://genome.ucsc.edu/cgi-bin/hgTracks?db=hs1&position=",
  hg38:"https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=",
            t2t:"https://genome.ucsc.edu/cgi-bin/hgTracks?db=hs1&position="};
/* Reverse the build's shard packing (build_dashboard.pack_repeats and, from layout 2,
   pack_record) into the row shapes the renderers use. Idempotent; needs LOOKUP loaded. */
const ROW_FIELDS=["aliases","coord","segments","geve","domains","hervarium","hvorf","hvnovel","hvext","hvscan","genes","dfam_best","hml2_detail","missillac"];
function unpackLocus(d){
  if(!d||d._unpacked) return d;
  const LK=(typeof LOOKUP!=="undefined"&&LOOKUP)||{};
  // layout 2 row tables: {k:[columns], r:[[values], ...]} -> [{column: value}, ...]
  for(const f of ROW_FIELDS){ const v=d[f];
    if(v&&!Array.isArray(v)&&v.k&&v.r) d[f]=v.r.map(r=>{const o={}; v.k.forEach((k,i)=>{o[k]=r[i];}); return o;}); }
  if(d.rep&&!d.repeats){
    const names=LK.repnames||[], rows=[];
    for(const asm of Object.keys(d.rep)){
      const c=d.rep[asm]; let p=0;
      for(let i=0;i<c.s.length;i++){
        p+=c.s[i]; const t=names[c.n[i]]||["?","?","?"];
        rows.push({assembly:asm,start:p,end:p+c.l[i],strand:c.d[i],rep_name:t[0],rep_class:t[1],
                   rep_family:t[2],pct_div:c.v[i]/10,n_loci:c.k[i]});
      }
    }
    d.repeats=rows;
  }
  if(!d.group_info) d.group_info=(LK.groups||{})[d.group]||{};
  if(!d.superfamily_info) d.superfamily_info=(LK.superfamilies||{})[d.group_info.superfamily]||{};
  d._unpacked=true;
  return d;
}
function coordOf(d,asm){return (d.coord||[]).find(c=>c.assembly===asm);}
/* Display genome (D78): hg38 when its coordinate is on a main chromosome (chr1-22, X, Y, M); otherwise T2T when
   present; otherwise hg38 (alt/unplaced). Alt and unplaced contigs are never preferred, because they may be left out
   of alignment and give misleading results. Mirrors build_dashboard.display_assembly(). */
const MAIN_CHROM=/^chr([0-9]{1,2}|X|Y|M)$/;
function displayAsm(d){ const hg=coordOf(d,"hg38"), t2=coordOf(d,"t2t");
  if(hg&&MAIN_CHROM.test(hg.chrom)) return "hg38"; if(t2) return "t2t"; return hg?"hg38":null; }
const MAPASM={};   // per-locus map override from the "hg38 map" / "T2T map" button (this page view only)

// ---- v0.2 transcriptional units -------------------------------------------
// The TU layer is a SEPARATE assignment from the locus layer: units are built
// from element walks, not from loci, so one locus can span several units and a
// unit can carry several loci. Absent for loci in no released v0.2 unit.
function tuPanel(d){
  const t=d.tu||{};
  // The TU layer was retired (D66, 2026-11-01): public bundles carry no units, so no panel is drawn.
  // A bundle that still has units (dormant --debug-local path) draws them as before.
  if(!t.units||!t.units.length) return "";
  const frag=[];
  if(t.n_tu_overlap_hg38>1) frag.push("hg38: spans "+t.n_tu_overlap_hg38+" units"+
    (t.dom_frac_hg38!=null?", dominant covers "+(100*t.dom_frac_hg38).toFixed(0)+"% of the locus":""));
  if(t.n_tu_overlap_t2t>1)  frag.push("t2t: spans "+t.n_tu_overlap_t2t+" units"+
    (t.dom_frac_t2t!=null?", dominant covers "+(100*t.dom_frac_t2t).toFixed(0)+"% of the locus":""));
  const warn = frag.length
    ? '<div class="note">'+esc(frag.join(" \u00b7 "))+
      ' \u2014 the locus is not coextensive with any single unit; the dominant unit is listed first</div>'
    : '';
  const rows=t.units.map(function(u){
    return '<tr><td><span class="cid" style="font-size:13px">'+esc(u.tu_id)+'</span></td>'+
      '<td>'+esc(u.group_call||"")+'<span class="note"> ('+esc(u.call_level||"")+')</span></td>'+
      '<td>'+esc(hum(u.verdict)||"")+'</td>'+
      '<td>'+esc(hum(u.provenance)||"")+'</td>'+
      '<td>'+esc(u.assemblies||"")+'</td>'+
      '<td>'+(u.internal_bp_hg38!=null?(+u.internal_bp_hg38).toLocaleString():
              (u.internal_bp_t2t!=null?(+u.internal_bp_t2t).toLocaleString()+' <span class="note">(t2t)</span>':""))+'</td>'+
      '<td>'+esc(hum(u.evidence)||"")+'</td>'+
      '<td>'+(u.is_chimeric?'<b>chimeric</b> ':'')+esc(u.member_groups||"")+'</td></tr>';
  }).join("");
  return '<div class="panel"><h2>Transcriptional unit (v0.2)</h2>'+
    '<div class="note">A separate assignment from the locus layer: units are built from '+
    'element walks, so a locus may span several units and a unit may carry several loci. '+
    'Cite the unit id only alongside the locus versioned_id.</div>'+warn+
    '<table class="tbl" style="margin-top:8px"><thead><tr><th>unit</th><th>group call</th>'+
    '<th>verdict</th><th>provenance</th><th>assemblies</th><th>internal bp</th>'+
    '<th>evidence</th><th>member groups</th></tr></thead><tbody>'+rows+'</tbody></table></div>';
}

function render(d,h){
  if(!d){$("view").innerHTML='<div class="empty">locus not found in bundle</div>';return;}
  d=unpackLocus(d);
  if(d.uid&&typeof history!=="undefined"&&history.replaceState&&typeof location!=="undefined"&&location.hash!=="#"+d.uid&&location.hash.indexOf("#"+d.uid+"/")!==0)
    try{ history.replaceState(null,"","#"+d.uid); }catch(_){}
  if(typeof LASTUID!=="undefined"&&d.uid){ LASTUID=d.uid; if(typeof setMode==="function") setMode("locus"); }
  const hg=coordOf(d,"hg38"),t2=coordOf(d,"t2t"),g=d.group_info||{},st=d.structure||{},xg=d.crossgenome||{};
  // graphic assembly: the display genome (displayAsm, D78) unless the reader switched this locus's map with the
  // toggle, which is offered when the display genome is T2T and an hg38 coordinate exists. T2T lanes are repeats-only.
  const da=displayAsm(d), gasm=(MAPASM[d.uid]&&coordOf(d,MAPASM[d.uid]))?MAPASM[d.uid]:da, gco=gasm?coordOf(d,gasm):null;
  const altAsm=(da==="t2t"&&hg)?(gasm==="t2t"?"hg38":"t2t"):null;
  const links=[hg?'<a class="ucsc" target="_blank" href="'+UCSC.hg38+hg.chrom+":"+(hg.start+1-1000)+"-"+(hg.end+1000)+'">UCSC hg38 ±1 kb</a>':"",
               t2?'<a class="ucsc" target="_blank" href="'+UCSC.t2t+t2.chrom+":"+(t2.start+1-1000)+"-"+(t2.end+1000)+'">UCSC T2T (hs1) ±1 kb</a>':""].join("");
  const dfb=(d.dfam_best||[])[0]||{};
  $("view").innerHTML=
   '<nav class="locnav" id="locnav" aria-label="sections of this locus page"></nav>'+
   '<div class="panel"><div class="idline"><span class="cid">'+esc(d.combined_id)+'</span>'+
     '<span class="idk">locus_uid</span><span class="uid">'+esc(d.uid)+'</span>'+
     '<span class="idk">cite as</span><span class="uid vid">'+esc(d.versioned_id)+'</span>'+
     '<button class="cpy" data-copy="'+esc(d.versioned_id)+'" title="copy the versioned_id \u2014 cite this one. locus_uid is the immutable primary key; combined_id is positional and may re-letter.">copy</button></div>'+
     posLine(d,hg,t2,da)+
     ((d.cn||[]).length?'<div class="note" style="font-style:normal;border-left:3px solid #e0b787;padding-left:8px">'+d.cn.map(esc).join("<br>")+"</div>":"")+
     statusLine(d)+
     glance(d)+
     '<div style="margin-top:9px">'+links+fastaButtons(d,hg,t2)+'</div>'+
     '<div class="note" id="fastanote" style="min-height:0"></div></div>'+
   insPanel(d)+
   '<div class="panel"><h2>Locus map ±1 kb ('+(gasm||"—")+')'+
     (gco&&gasm!=="hg38"?' <span class="note" style="font-weight:400">— '+(hg?'hg38 copy only on '+esc(hg.chrom)+
       ' (alt/unplaced), so T2T is the display genome;':'hg38 coordinate absent;')+
       ' gene models, gEVE ORFs and HERVarium domains are hg38-only and are omitted</span>':"")+
     (gco&&gasm==="hg38"&&da==="t2t"?' <span class="note" style="font-weight:400">— drawn on hg38 '+esc(hg.chrom)+
       ' on request; the display genome is T2T</span>':"")+
     (gco?'<span class="dlbtns"><button class="ucsc dl" data-dl="svg" title="download this map as SVG '+
       '(drawn in your browser)">SVG</button><button class="ucsc dl" data-dl="png" title="download this map as PNG, '+
       '2\u00d7 resolution (drawn in your browser)">PNG</button>'+dlt("features","features TSV","every feature drawn on this map, one row each, with coordinates")+
       (altAsm?'<button class="ucsc asmtog" data-asm="'+altAsm+'" title="redraw this map on '+(altAsm==="hg38"?"hg38":"T2T")+
         ' (this view only)">'+(altAsm==="hg38"?"hg38 map":"T2T map")+'</button>':"")+
       (gasm==="hg38"&&d.cv?dlt("coverage","coverage TSV","mean coverage per 100-bp bin for every tissue group (the coverage view\u2019s values)"):"")+'</span>':"")+
     '</h2>'+
     '<div id="gfx">'+
     (gco?'<div class="note">rendering…</div>'
        :'<div class="note">no hg38 or t2t coordinate — graphic unavailable</div>')+'</div>'+
     '</div>'+
   '<div class="panel"><h2>Aliases — '+new Set(d.aliases.map(a=>a.alias_type)).size+' types<span class="dlbtns">'+dlt("aliases","TSV","all aliases of this locus")+'</span></h2>'+aliasTable(d.aliases)+'</div>'+
   '<div class="two">'+
     '<div class="panel"><h2>Locus</h2><dl class="kv">'+
       // rows with no value are listed once, muted, instead of printing a dash each (stage-2 rebuild)
       kvs([["group",d.group],["band",d.band],["origin",d.origin],["structure",st.structure?structWords(st.structure):null],["category",st.category],
            ["LTR names",st.ltr_names],["internal names",st.int_names],["tandem/nested",st.structure?(st.is_tandem_or_nested?"yes":"no"):null]])+
       kv("segments",d.segments.length+(d.segments.length?"":" (none stored)"))+
       // kvh, not kv: the value carries markup (kv escapes it, which printed the <span> tags as text)
       (d.poly?kvh("population",esc(d.poly.state)+(d.poly.kind==="insertion"?"":
         ' <span class="m">'+d.poly.n_loss+" of "+d.poly.n_assessed+" haplotypes lack the interior</span>")):"")+
       spliceKv(d)+
     '</dl></div>'+
     '<div class="panel"><h2>Group — '+esc(d.group)+(d.group?'<span class="dlbtns"><a class="ucsc" href="#browse?g='+encodeURIComponent(d.group)+
       '" title="open the Browse tab filtered to this group">browse this group</a></span>':"")+'</h2><dl class="kv">'+
       // 50 groups made or renamed by the November 2026 regroup have no row in the group table yet (DC-52 a: rebuilt
       // at the pre-release recompute). Say so once instead of printing eight empty rows.
       (g.superfamily==null&&g.herv_class==null&&g.n_loci==null&&g.intModel==null
        ? kv("catalog loci in group",g.n_catalog)+kvh("characterisation",'<span class="m">not yet characterised \u2014 this group was formed or renamed in the November 2026 regroup; superfamily, class, models and LTR summaries are computed at the pre-release recompute</span>')
        : kvs([["superfamily",g.superfamily],["HERV class",g.herv_class],["Telescope loci characterised",g.n_loci],["catalog loci in group",g.n_catalog],
            ["int model",g.intModel],["RepBase class",g.repbase_class],["HERVd family",g.hervd_family],["dominant LTR",g.dominant_ltr],
            ["with flanking LTR",g.frac_with_flanking_ltr==null?null:(100*g.frac_with_flanking_ltr).toFixed(1)+"%"],["extension verdict",g.extension_verdict]]))+
       // Lineage is many-to-many with group, so it gets two rows, never one:
       // the viewed locus's own Navigator lineage(s) -- exact -- and the
       // group's dominant lineage carried WITH its share, so a reader can see
       // when "dominant" means 85% and when it means 38%.
       lineageKv(d,g)+
       // Loci RepeatMasker counts as one element. Sits with group/identity rather than
       // in the map panel: it is a statement about what this locus IS relative to its
       // neighbours, and it is the first thing to check before reading a per-locus count
       // as element-specific.
       rmShareKv(d)+
     '</dl></div></div>'+
   popPanel(d)+
   tuPanel(d)+
   cclePanel(d)+
   tissuePanel(d)+rnaAtlasPanel(d)+
   // transcription evidence sits next to the TU panel: both describe what is
   // transcribed here, and the split question reads them together
   (typeof txPanel==="function"?txPanel(d):"")+
   (typeof jxPanel==="function"?jxPanel(d):"")+
   '<div class="panel"><h2>Coordinates</h2>'+coordTable(d,xg)+'</div>'+
   hml2Panel(d.hml2_detail)+
   missillacPanel(d.missillac)+
   (dfb.consensus_name?'<div class="panel"><h2>Dfam best alignment</h2><dl class="kv">'+
       kv("consensus",dfb.consensus_name)+kv("accession",dfb.dfam_accession)+
       kv("% identity",dfb.pct_identity==null?null:Number(dfb.pct_identity).toFixed(1))+
       kv("consensus coverage",dfb.cons_cov==null?null:(100*dfb.cons_cov).toFixed(1)+"%")+
       kv("SW score",dfb.sw_score)+kv("quality",dfb.aln_quality)+'</dl></div>':"")+
   (d.geve.length?'<div class="panel"><h2>gEVE ORFs — '+d.geve.length+'</h2>'+tbl(d.geve,
      ["geve_orf_id","orf_class","hg38_chrom","hg38_orf_start","hg38_orf_end","orf_strand"])+'</div>':"")+
   (d.domains.length?'<div class="panel"><h2>HERVarium domains — '+d.domains.length+'</h2>'+tbl(d.domains,
      ["gene","domain_desc","element","status","domain_score","hg38_start","hg38_end","strand"])+'</div>':"")+
   hervariumPanel(d)+hvorfPanel(d)+geneExprPanel(d)+
   (d.genes.length?'<div class="panel"><h2>Overlapping genes — '+d.genes.length+' rows</h2>'+tbl(d.genes,
      ["genome","source","ref_gene_name","ref_gene_id","gene_type","overlap_type","overlap_bp","exon_overlap_bp","n_transcripts"])+'</div>':"")+
   (d.segments.length?'<div class="panel"><h2>Segments — '+d.segments.length+'</h2>'+tbl(d.segments,
      ["seg_index","segment_class","repName","repFamily","repClass","chrom","start","end","strand","span","rmsk_sw_score"])+'</div>':"")+
   absentPanel(d,dfb);
  if(gco) drawLocus(d,gco,gasm);
  decorate(d);
  document.querySelectorAll("button.fa").forEach(b=>b.onclick=()=>fetchFasta(d,b.dataset.fa,$("fastanote")));
  document.querySelectorAll("button.asmtog").forEach(b=>b.onclick=()=>{ MAPASM[d.uid]=b.dataset.asm;
    const y=(typeof window!=="undefined"&&window.scrollY)||0; render(d,h); try{ window.scrollTo(0,y); }catch(_){} });
  document.querySelectorAll("button.dl").forEach(b=>b.onclick=()=>downloadMap(d,gasm,b.dataset.dl));
  document.querySelectorAll("button.dlt").forEach(b=>b.onclick=()=>downloadTSV(d,gasm,b.dataset.tsv));
  document.querySelectorAll("button.tsbars").forEach(b=>b.onclick=()=>{ TS_BARS=!TS_BARS;
    const y=(typeof window!=="undefined"&&window.scrollY)||0; render(d,h); try{ window.scrollTo(0,y); }catch(_){} });
  document.querySelectorAll("button.raview").forEach(b=>b.onclick=()=>{ RA_VIEW=RA_VIEW==="strip"?"rows":"strip";
    const y=(typeof window!=="undefined"&&window.scrollY)||0; render(d,h); try{ window.scrollTo(0,y); }catch(_){} });
  document.querySelectorAll("button.tsview").forEach(b=>b.onclick=()=>{ TS_VIEW=TS_VIEW==="simple"?"full":"simple";
    const y=(typeof window!=="undefined"&&window.scrollY)||0; render(d,h); try{ window.scrollTo(0,y); }catch(_){} });
  document.querySelectorAll("button.tsv").forEach(b=>b.onclick=()=>{
    TS_ALL=b.dataset.ts==="1"; const c=$("tschart"); if(c) c.innerHTML=tsChart(d);
    document.querySelectorAll("button.tsv").forEach(x=>x.classList.toggle("on",x.dataset.ts===b.dataset.ts)); });
}
const how=(label,html)=>'<details class="how"><summary>'+label+'</summary><div class="note">'+html+"</div></details>";
function kv(k,v){return "<dt>"+esc(k)+"</dt><dd>"+fmt(v)+"</dd>";}
/* kv() escapes its value through fmt(), which is right for a bare catalog field and wrong
   for a value assembled here from markup -- the Population panel rendered its own
   <span class="m"> tags as visible text. kvh() takes already-built HTML: every variable
   interpolated into it must be esc()'d by the caller. */
/* kv rows for [key, value] pairs; empty values are collected into one muted "not recorded" row. */
function kvs(pairs){ const miss=[]; let h="";
  for(const [k,v] of pairs){ if(v==null||v===""||(typeof v==="number"&&isNaN(v))) miss.push(k); else h+=kv(k,v); }
  return h+(miss.length?'<dt class="nrec">not recorded</dt><dd class="nrec">'+esc(miss.join(", "))+"</dd>":""); }
function kvh(k,html){return "<dt>"+esc(k)+"</dt><dd>"+(html==null||html===""?"\u2014":html)+"</dd>";}
/* Catalog codes shown as values (keep_released, ltr_and_internal, ...) read as words. */
const hum=v=>v==null?v:String(v).replace(/_/g," ");
/* LIL -> "LTR – internal – LTR (LIL)": the structure code spelled out, code kept. */
function structWords(c){
  if(!c||!/^[LI]+$/.test(c)||c.length>9) return c;
  return c.split("").map(x=>x==="L"?"LTR":"internal").join(" \u2013 ")+" ("+c+")";
}
/* Position line under the identifiers: where the locus is, without scrolling to Coordinates. */
function posLine(d,hg,t2,da){
  const one=(asm,c)=>c?'<span class="mono">'+asm+" "+esc(c.chrom)+":"+ivx(c.start,c.end)+"</span> ("+
    (c.strand==="+"||c.strand==="-"?(c.strand==="-"?"\u2212":"+")+" strand":"strand unknown")+") \u00b7 "+bpx(c.end-c.start):"";
  // display genome first (D78); the other assembly follows as a short coordinate
  let parts;
  if(da==="t2t"&&t2){ parts=[one("T2T",t2)]; if(hg) parts.push('<span class="mono">hg38 '+esc(hg.chrom)+":"+ivx(hg.start,hg.end)+"</span>"); }
  else { parts=[one("hg38",hg),hg?"":one("T2T",t2)].filter(Boolean);
    if(hg&&t2) parts.push('<span class="mono">T2T '+esc(t2.chrom)+":"+ivx(t2.start,t2.end)+"</span>"); }
  return parts.length?'<div class="posline">'+parts.join(" \u00b7 ")+neighbours(d)+"</div>":"";
}
/* The catalog loci on either side of this one on its hg38 chromosome (any group), from the
   search index's list table; absent when the index is not loaded or the locus has no hg38 position. */
let NEIGH=null;
function neighbours(d){
  if(typeof LM==="undefined"||!LM||typeof FZ==="undefined"||!FZ||!FZ.uids) return "";
  if(!NEIGH){ const R=LM.rows, ord=[]; for(let i=0;i<R.length;i++) if(R[i][3]>=0&&R[i][4]>=0) ord.push(i);
    ord.sort((a,b)=>R[a][3]-R[b][3]||R[a][4]-R[b][4]||a-b); NEIGH={ord,at:new Map(ord.map((i,n)=>[FZ.uids[i],n]))}; }
  const n=NEIGH.at.get(d.uid); if(n==null) return "";
  const R=LM.rows, me=R[NEIGH.ord[n]], one=(k,lab)=>{ const i=NEIGH.ord[k]; if(i==null||R[i][3]!==me[3]) return "";
    const gap=k<n?me[4]-R[i][5]:R[i][4]-me[5];
    return '<a href="#'+FZ.uids[i]+'" title="'+lab+" catalog locus on "+esc(LM.chroms[me[3]])+", "+(gap>0?gap.toLocaleString()+" bp away":"overlapping")+'">'+(k<n?"\u2039 ":"")+esc(R[i][0])+(k>n?" \u203a":"")+"</a>"; };
  const a=one(n-1,"previous"), b=one(n+1,"next");
  return a||b?'<span class="neigh">neighbours: '+[a,b].filter(Boolean).join(" \u00b7 ")+"</span>":"";
}
/* At-a-glance strip. Every chip restates a figure from a panel below and jumps to it;
   nothing here is computed differently from its panel. Chips that qualify how the
   expression panels may be read (intronic, host-exonic, host-following, low unique
   mappability) are drawn as warnings so the caveat is visible before the data. */
// ---- Population structure (S35) -------------------------------------------------
// Counts, never frequencies, are what the catalog stores: the denominator moves as
// haplotypes are added. The panel shows both and derives the percentage for display.
function pctOf(n,d){ return (d&&d>0)?(100*n/d).toFixed(1)+"%":"\u2014"; }

/* Copy number across haplotypes. dist rows are [copies, haplotypes, chain-confirmed,
   chain-gap, rare?]. Every state whose measured internal length fits an integer multiple of
   the reference unit is listed, including states below the 2-haplotype / 1% bar (marked
   rare) and states the chain check could not confirm. The chain caveat is not incidental: a
   tandem expansion opens a gap in the hg38<->haplotype chain, so the check that confirms the
   interval fails on exactly the largest states -- the reason this panel used to report K108
   as "1-2 copies" while one haplotype carries 6. */
/* Loci that RepeatMasker counts as ONE element. rmshare rows are
   [repnames, elem_span, this locus's overlap_bp, [[uid, combined_id, overlap_bp], ...]].
   Where one element carries several loci the catalog has split a single annotated
   insertion -- an unrelated repeat landed inside it, or Telescope drew a boundary
   through it. The loci stay separate; this row just says who else is on the element,
   so a read assigned to one can be checked against the others. */
function rmShareKv(d){
  const rs=d&&d.rmshare; if(!rs||!rs.length) return "";
  const rows=rs.map(function(e){
    const names=esc(e[0]), span=bpx(e[1]), mine=e[2];
    const links=e[3].map(function(o){
      return '<a href="#'+esc(o[0])+'" title="'+esc(o[1])+" covers "+o[2].toLocaleString()+
             ' bp of this element">'+esc(o[1])+"</a>";
    }).join(", ");
    return "<div>"+links+' <span class="m">\u2014 '+names+", "+span+
           " element; this locus covers "+mine.toLocaleString()+" bp of it</span></div>";
  }).join("");
  return kvh("same RepeatMasker element",
    rows+' <span class="m">RepeatMasker annotates these loci as parts of a single element. '+
    "They are kept separate here, but a read placed on one may belong to another \u2014 check "+
    "them together before treating a per-locus count as element-specific.</span>");
}

function cnKv(p){
  const c=p&&p.cn; if(!c||!c.dist||c.dist.length<2) return "";
  const sup=i=>c.dist.map(r=>r[i]).reduce((a,b)=>a+b,0);
  const parts=c.dist.map(r=>r[0]+"\u00d7 in "+r[1]+(r[4]?"*":"")).join(", ");
  const lo=c.dist[0][0], hi=c.dist[c.dist.length-1][0];
  /* -1 in the chain columns means the chain was NOT RECOMPUTED for this locus (it was
     refreshed in a re-projection run that made no chain pass), which is different from 0
     ("the chain confirms none of these"). Such rows are excluded from the gap list and
     reported separately below, so an absent chain row is never read as a failed check. */
  const nochain=c.dist.filter(r=>r[2]<0);
  const gap=c.dist.filter(r=>r[2]===0&&r[3]>0);
  let out=kvh(c.multi?"tandem copy number":"interior copies",
    (c.multi?"<strong>varies "+lo+"\u2013"+hi+" copies</strong>":lo+"\u2013"+hi+" copies")+
    ' <span class="m">'+esc(parts)+" of "+c.n+" haplotypes; reference has "+c.ref+
    (sup(4)?"; * carried by one haplotype or under 1% of calls":"")+"</span>");
  if(gap.length) out+=kvh("not chain-confirmed",
    esc(gap.map(r=>r[0]+"\u00d7").join(", "))+' <span class="m">'+
    gap.reduce((a,r)=>a+r[1],0)+" haplotype(s). The expansion itself opens a gap in the hg38 chain, "+
    "so placement could not be confirmed; the measured length still fits an exact multiple of the "+
    "reference internal unit, which is why the state is listed rather than dropped.</span>");
  if(nochain.length) out+=kvh("chain check",
    '<strong>not recomputed</strong> <span class="m">this locus was refreshed in a '+
    "re-projection run that made no chain pass, so no call here is chain-confirmed or "+
    "chain-contradicted \\u2014 the check was simply not performed. The copy-number states "+
    "rest on the interior measurement and the padded-span change.</span>");
  return out;
}

/* The inserted element, drawn in its OWN panel on its OWN axis (0..carrier_ins_bp).
   It cannot share the locus map's axis: the element occupies no reference bases, so any bar
   on the reference scale reads as flank sequence that is not there. Offsets are measured in
   the canonical carrier assembly and are not reference coordinates -- the panel heading and
   the axis caption both say so. Regions with no RepeatMasker annotation are left as
   background rather than filled, so a 94 kb insertion with 26 kb of annotated repeat does
   not read as 94 kb of ERV. */
function insPanel(d){
  const p=d.poly; if(!p||p.kind!=="insertion") return "";
  const ins=p.carrier_ins_bp||p.ins_bp||0;
  /* RepeatMasker splits one internal region into adjacent fragments of the same name (K113's
     element is reported as two HERVK-int pieces 72 bp apart). Drawn as separate blocks those
     read as two tandem copies. Adjacent fragments of the same repeat and class are joined when
     the gap is small AND the joined length still fits one full-length unit for the group, so a
     genuine tandem duplication -- which exceeds the unit, or is separated by an LTR -- stays
     drawn as the two copies it is. The fragment count is kept in the tooltip. */
  const MAXGAP=250;
  const segs=(()=>{
    const s=(p.seg||[]).slice().sort((a,b)=>a[0]-b[0]), unit=p.int_unit||0, o=[];
    for(const g of s){
      const t=o[o.length-1];
      if(t&&t[2]===g[2]&&t[3]===g[3]&&g[0]-t[1]<=MAXGAP&&
         (!unit||g[1]-t[0]<=unit*1.15)){ t[1]=g[1]; t[5]=(t[5]||1)+1; }
      else o.push([g[0],g[1],g[2],g[3],g[4],1]);
    }
    return o;})();
  const W=1080, L=MAPL, R=14, H=26, IW=W-L-R, Y=8;
  const xi=o=>L+(ins?Math.min(Math.max(o,0),ins)/ins:0)*IW;
  let body='<rect x="'+L+'" y="'+Y+'" width="'+IW+'" height="'+H+'" fill="var(--rep-low)" '+
           'fill-opacity="0.18" stroke="var(--line)" stroke-width="0.8" rx="1.5"/>';
  for(const sg of segs){
    const isL=sg[3]==="ltr", c=isL?"var(--ltr)":"var(--int)";
    const a=xi(sg[0]), b=xi(sg[1]), w=Math.max(1,b-a);
    body+=rect(a,Y,w,H,c,card(sg[2],[["part",isL?"LTR":"internal"],
      ["offset in insertion",sg[0].toLocaleString()+"\u2013"+sg[1].toLocaleString()+" bp"],
      ["length",bpx(sg[1]-sg[0])],["strand",sg[4]],["measured in",p.carrier],
      ["RepeatMasker fragments",sg[5]>1?sg[5]+" adjacent fragments of the same repeat, joined "+
        "(one region split by RepeatMasker, not tandem copies)":null],
      ["note","carrier-assembly offsets, not reference coordinates"]],c));
    if(fits(w,sg[2],9.5)) body+=lbl((a+b)/2,Y+17,sg[2],"var(--on-strong)",9.5,"middle",true);
  }
  if(!segs.length) body+=lbl(L+IW/2,Y+17,"no carrier RepeatMasker segments stored",
    "var(--on-rep)",9.5,"middle",true);
  // axis for the element's own scale
  const yA=Y+H+6; let ax=line(L,yA,L+IW,yA,"var(--axis)",1);
  for(let i=0;i<=5;i++){const o=ins*i/5, X=xi(o);
    ax+=line(X,yA,X,yA+4,"var(--axis)",1)+
      lbl(X,yA+15,Math.round(o).toLocaleString(),"var(--mut)",10,
          i===0?"start":i===5?"end":"middle",true);}
  const exp=p.est_copies!=null&&p.est_copies>=1.6;
  // "x a full-length unit", not "tandem copies": what is measured is total internal bp over a
  // unit length. At MER4_14q32.33g the internal fragments are scattered across a 61 kb
  // insertion rather than arranged as an array, so asserting a tandem arrangement would claim
  // more than the measurement supports.
  ax+=lbl(L,yA+30,"offset within the inserted element (bp) \u00b7 measured in "+(p.carrier||"?")+
      " \u00b7 "+bpx(ins)+" total"+(exp?"  \u00b7  internal content \u2248 "+Math.round(p.est_copies)+
      "\u00d7 a full-length unit":""),"var(--mut)",10.5,"start",true);
  const lg='<div class="lg"><span><i style="background:var(--ltr)"></i>ERV LTR</span>'+
    '<span><i style="background:var(--int)"></i>ERV internal</span>'+
    '<span><i style="background:var(--rep-low);opacity:.35"></i>no repeat annotation</span>'+
    '<span style="margin-left:auto">hover for details</span></div>';
  return '<div class="panel"><h2>Inserted element \u2014 '+bpx(ins)+
    ' <span class="note" style="font-weight:400">\u2014 absent from hg38 and T2T; drawn on its own '+
    'axis in carrier coordinates</span></h2>'+
    '<div id="insgfx"><svg viewBox="0 -6 '+W+' '+(yA+40)+'" width="'+W+'">'+body+ax+"</svg>"+lg+
    '<div class="note">This element is not in either reference, so it has no reference '+
    'coordinates and is not drawn on the locus map below. The map below shows the '+
    '<strong>empty insertion site</strong> \u2014 the greyed band \u2014 with the annotated reference '+
    'flanks on either side. '+(exp?"The annotated internal sequence in this insertion totals "+
      Math.round(p.est_copies)+"\u00d7 a full-length internal unit for this group \u2014 more internal "+
      "sequence than one provirus carries. Whether those copies sit as a tandem array is not "+
      "established here: only total internal bp was measured. ":"")+
    'Counts of carriers are in the Population structure panel.</div></div></div>';
}

function popPanel(d){
  const p=d.poly; if(!p) return "";
  // Only panel when there is a finding: an insertion locus, a non-reference call, or a
  // caveat. Fixed / not-assessable loci report their state as one line in the Locus panel
  // instead, so panel order is unchanged for the ~35k loci with nothing to add.
  if(p.kind!=="insertion" && !p.n && !p.caveat && !(p.cn&&p.cn.multi)) return "";
  const nh=p.n_haplotypes||0, na=p.n_assessed||0;
  const unres=Math.max(0,nh-na);
  let rows="", head="", note="";
  if(p.kind==="insertion"){
    head="Population structure \u2014 insertion absent from both references";
    const ec=p.est_copies;
    rows=kvh("carrier haplotypes",p.n+" of "+nh+' <span class="m">'+pctOf(p.n,nh)+"</span>")+
         kv("inserted length",(p.ins_bp||0).toLocaleString()+" bp")+
         kv("inserted element",p.ann||p.family||null)+
         (p.int_bp?kvh("element content",
            (p.ltr_bp||0).toLocaleString()+" bp LTR + "+(p.int_bp||0).toLocaleString()+
            ' bp internal <span class="m">'+pctOf((p.ltr_bp||0)+(p.int_bp||0),p.carrier_ins_bp||p.ins_bp||0)+
            " of the insertion is annotated repeat</span>"):"")+
         (ec!=null?kvh("internal copies",
            (ec>=1.6?"<strong>\u2248"+Math.round(ec)+"\u00d7 a full-length unit</strong>":ec.toFixed(2).replace(/0+$/,"")+"\u00d7")+
            ' <span class="m">'+(p.int_bp||0).toLocaleString()+" bp internal over a "+
            (p.int_unit||0).toLocaleString()+" bp full-length unit for this group</span>"):"")+
         kv("canonical carrier",p.carrier)+
         kvh("anchor",(p.anchor_bp||0)+" bp insertion site"+(p.t2t?" (hg38 and T2T)":" (hg38 only)"))+
         (p.mhc?kv("MHC","yes \u2014 counts are per event, not per alt contig"):"");
    note="This element is <strong>not present in hg38 or T2T-CHM13</strong>. The coordinate above is a "+
         (p.anchor_bp||0)+" bp anchor marking the empty insertion site in the reference; the element itself "+
         "was measured in the carrier assembly named above. "+esc(p.anchor_basis||"")+
         " Internal copies are internal bp over a full-length internal unit for the group, not a count of "+
         "RepeatMasker segments \u2014 RepeatMasker routinely splits one internal region in two, so counting "+
         "segments would report duplications that are not there.";
  }else{
    head="Population structure \u2014 "+esc(p.state);
    rows=kv("structural state",p.state)+
         kvh("interior absent",p.n_loss+" of "+na+' <span class="m">'+pctOf(p.n_loss,na)+"</span>")+
         (p.n_gain?kvh("extra interior copy",p.n_gain+" of "+na+' <span class="m">'+pctOf(p.n_gain,na)+
            (p.n_gain_unval?"; "+p.n_gain_unval+" unvalidated":"")+"</span>"):"")+
         /* Internal-only expansions carry no LTR annotation on either side, sit almost entirely
            in sequence short reads cannot address (median interior callability 0.000, 72% of
            such loci under half callable) and have had no assembly-internal check -- no spanning
            reads, depth ratio or host-flank alignment. They are shown as a finding to follow up,
            never as an established copy-number state. */
         (p.n_gain_unval?kvh("unvalidated expansion",
            "<strong>"+p.n_gain_unval+" of "+p.n_gain+" extra-copy calls</strong>"+
            ' <span class="m">internal-only: no LTR is annotated on either the reference or the '+
            "haplotype side. These loci lie almost entirely in sequence short reads cannot "+
            "address, and no assembly-internal support (spanning reads, read depth against the "+
            "local flank, host-flank alignment) has been computed. Treat as a lead, not a "+
            "copy-number state.</span>"):"")+
         kvh("haplotypes assessed",na+" of "+nh+(unres?' <span class="m">'+unres+" unresolved</span>":""))+
         /* Chain provenance (S36): the chain is no longer a gate on which cells may be called
            -- a tandem expansion opens a chain gap by construction, so gating on it dropped the
            largest copy-number states and 13 of 14 HML-2 array loci. It is reported instead, so
            a call the chain independently confirms is distinguishable from one it cannot. */
         ((p.n_loss_agree!=null&&p.n)?kvh("chain-confirmed calls",
            ((p.n_loss_agree||0)+(p.n_gain_agree||0))+" of "+p.n+
            ' <span class="m">'+pctOf((p.n_loss_agree||0)+(p.n_gain_agree||0),p.n)+
            " \u2014 the rest sit in a chain gap, which a tandem expansion or a deletion opens by "+
            "construction; they rest on the interior measurement and the padded-span change</span>"):"")+
         (p.chain_addr===0?kvh("chain placement",
            '<strong>none</strong> <span class="m">the hg38\u2194haplotype chain does not place this '+
            "locus in any haplotype, so no call here is chain-confirmed</span>"):"")+
         cnKv(p)+
         /* Non-integral expansion (S45): both expansion signals fire but the interior is not a
            whole number of reference units, so these are NOT copy-number states. Until S45 they
            were recorded as "reference" -- indistinguishable from no variation at all. The
            content split says what the extra sequence is. Caveat carried in the text: the
            per-haplotype RepeatMasker is LTR-class only, so anything outside these categories
            is non-LTR repeat or unique sequence and the two cannot be told apart. */
         (p.n_gain_nonintegral?kvh("non-integral expansion",
            "<strong>"+p.n_gain_nonintegral+" of "+na+"</strong>"+
            ' <span class="m">'+pctOf(p.n_gain_nonintegral,na)+" \u2014 the interior grew, but not by a "+
            "whole number of reference units, so this is not a copy-number state. Extra sequence is "+
            ({same_family:"the <strong>same family</strong> as this locus\u2019s own internal annotation",
             other_family:"predominantly a <strong>different family</strong> \u2014 read the composition "+
               "table before treating it as this element\u2019s",
             mixed:"a <strong>mix</strong> of this family and others",
             same_family_neighbour_locus:"the same family, but <strong>another catalog locus of that "+
               "family sits inside this window</strong>, so it may be that locus\u2019s sequence",
             neighbour_insertion_bleed:"a <strong>catalogued non-reference insertion</strong> next door "+
               "bleeding into this window \u2014 not this element",
             not_probed:"<strong>not characterised</strong> (locus outside the probe query)"
            }[p.nonintegral_content]||"not characterised")+
            ". Per-haplotype RepeatMasker is LTR-class only, so bp outside these categories is "+
            "non-LTR repeat or unique sequence and the two cannot be separated.</span>"):"")+
         (p.hg38_internal_deficit?kvh("hg38 annotation deficit",
            '<strong>reference under-annotates this interior</strong> <span class="m">same-family '+
            "internal sequence exceeds the hg38 annotation by at least 1.3\u00d7 in at least 90% of "+
            "haplotypes, so the shortfall is in the reference annotation rather than variation among "+
            "the sampled genomes. Reference-derived interior length is an underestimate here.</span>"):"")+
         (p.call_source?kvh("call provenance",
            '<strong>'+esc(hum(p.call_source))+'</strong> <span class="m">'+
            ({v1_unmerged_window:"this locus\u2019s calls come from the earlier query geometry, whose "+
               "window did not merge this provirus with a nearby solo-LTR site; in the current "+
               "geometry the aligner mis-anchored the interior onto that site. Two haplotypes "+
               "absent from that run are not assessed here.",
             v3_window:"recomputed from the 2026 re-projection against current locus extents. "+
               "Chain verdicts were not recomputed for that run, so no call here is chain-confirmed.",
             v3_kit76:"recomputed from the targeted re-projection built for loci whose extents "+
               "changed in the internal-fragment merge. Chain verdicts were not recomputed, so no "+
               "call here is chain-confirmed."
            }[p.call_source]||"non-default call provenance.")+"</span>"):"")+
         (p.caveat?kvh("caveat","<strong>"+esc(p.caveat)+"</strong>"):"");
    note="Interior presence/absence across "+nh+" haplotype-resolved HPRC assemblies ("+
         Math.round(nh/2)+" donors). A locus counts as <em>labile</em> when the interior is absent in "+
         "at least 1% of assessed haplotypes. Unresolved haplotypes are those where the window did not "+
         "align confidently or the chain did not confirm placement \u2014 they are excluded from the "+
         "denominator, not counted as reference.";
  }
  return '<div class="panel"><h2>'+head+'</h2><dl class="kv">'+rows+'</dl>'+
         '<div class="note">'+note+"</div></div>";
}

function glance(d){
  const LK=(typeof LOOKUP!=="undefined"&&LOOKUP)||{}, g=d.group_info||{}, st=d.structure||{}, out=[];
  const chip=(sec,k,v,warn,tip)=>out.push('<a class="chip'+(warn==="find"?" find":warn?" warn":"")+'" data-go="'+sec+'"'+(tip?' title="'+esc(tip)+'"':"")+
    '><span class="k">'+esc(k)+"</span>"+v+"</a>");
  chip("locus","group",esc(d.group||"\u2014")+(g.herv_class?' <span class="m">class '+esc(g.herv_class)+"</span>":""));
  if(st.structure) chip("locus","structure",esc(structWords(st.structure))+(st.category?' <span class="m">'+esc(st.category)+"</span>":""));
  // Pangenome polymorphism: shown only when there is something to say -- an insertion locus,
  // or a reference locus with at least one non-reference call. Each figure restates the panel.
  // cn.multi is included because copy-number variation can exist at a locus whose interior is
  // never wholly absent or gained (n = 0): the chip must not disappear for those loci.
  if(d.poly&&(d.poly.kind==="insertion"||d.poly.n>0||(d.poly.cn&&d.poly.cn.multi))){
    const p=d.poly, nh=p.n_haplotypes||0, na=p.n_assessed||0;
    if(p.kind==="insertion")
      chip("pop","population","Absent from both references <span class=\"m\">carried by "+p.n+" of "+nh+" haplotypes</span>",true,
           "This element is not in hg38 or T2T; the catalog coordinate is a "+(p.anchor_bp||0)+" bp insertion-site anchor");
    else if(p.n_gain_unval)
      chip("pop","population","Unvalidated expansion"+
           ' <span class="m">'+p.n_gain_unval+" of "+p.n_gain+" extra-copy calls are internal-only</span>",true,
           "Internal-only expansion: no LTR annotated on either side, almost entirely in sequence short reads cannot address, and no assembly-internal support computed. A lead, not a copy-number state.");
    else if(p.cn&&p.cn.multi)
      chip("pop","population","Variable tandem copies"+
           ' <span class="m">'+p.cn.dist[0][0]+"\u2013"+p.cn.dist[p.cn.dist.length-1][0]+
           " copies across "+p.cn.n+" haplotypes</span>",true,
           "Interior copy number varies between haplotypes, not just presence/absence");
    else
      chip("pop","population",esc(p.state)+' <span class="m">interior absent in '+p.n_loss+" of "+na+" haplotypes</span>",
           p.state==="labile",
           "Interior presence/absence across HPRC haplotypes; "+Math.max(0,nh-na)+" haplotypes unresolved");
  }
  const ts=d.ts, TM=LK.tissue;
  if(ts&&TM){
    const C=TM.cx||{}, cx=ts.cx;
    if(cx&&C.primary){
      const prim=C.primary[cx[0]], xcl=C.exonic_class[cx[2]], own=cx[7]===1, genes=cx[6]?cx[6].split("|").join(", "):"";
      if(prim==="intronic") chip("tissues","genomic context","Intronic in "+esc(genes||"a host gene")+' <span class="m">detection is not element-specific</span>',true);
      else if(prim==="exonic"&&own) chip("tissues","genomic context","Own gene model <span class=\"m\">GENCODE v50</span>");
      else if(prim==="exonic"&&(xcl==="exonised"||xcl==="antisense_only"))
        chip("tissues","genomic context","Exonic in a"+(xcl==="exonised"?" host":"n antisense")+" transcript"+(genes?" ("+esc(genes)+")":"")+' <span class="m">detection may be host signal</span>',true);
      else if(prim==="exonic") chip("tissues","genomic context","Starts a transcript"+(genes?" ("+esc(genes)+")":"")+' <span class="m">GENCODE v50</span>');
      else chip("tissues","genomic context","Intergenic");
    }
    const se=d.se, SM=LK.strand;
    if(se&&SM){
      if(se[7]) chip("tissues","stranded RNA",'\u2605 Element-strand candidate <span class="m">own-strand signal '+(2**(se[4]/100)).toFixed(1)+"\u00d7 its flanks</span>","find",
        "Intronic, host transcribed antisense: unstranded data cannot see this element, but stranded RNA-seq puts its own-strand signal well above the surrounding intron.");
      else if(se[0]>=2||se[1]+se[2]>=2) chip("tissues","stranded RNA","Own-strand RNA <span class=\"m\">"+(se[0]+se[1]+se[2])+" stranded samples</span>");
    }
    const hgq=ts.hg, rf=100*((TM.host||{}).rho_flag||0.5);
    if(hgq&&hgq[2]!=null&&hgq[2]>=rf) chip("tissues","host gene","Coverage follows "+esc(hgq[1])+' <span class="m">\u03c1 = '+(hgq[2]/100).toFixed(2)+"</span>",true);
  }
  const mst=((d.mappability||{}).stats||{}), um=displayAsm(d)==="t2t"?(mst.umap100_t2t||mst.umap100_hg38):(mst.umap100_hg38||mst.umap100_t2t);
  if(um&&!um.no_data&&um.frac!=null) chip("map","uniquely mappable",(100*um.frac).toFixed(0)+'% <span class="m">of locus, Umap 100-mers</span>',um.frac<0.5,
    um.frac<0.5?"Less than half of this locus has unique 100-mers: reads are shared with other copies, so read-based signal here depends on the aligner.":"");
  const nN=(d.hvnovel||[]).filter(o=>o.frac>=EXT_AF).length;
  const nS=(d.hvscan||[]).length;
  const nO=(d.geve||[]).length, nH=(d.hvorf||[]).length, nD=(d.domains||[]).length;
  if(nO||nH||nD||nN||nS) chip("tables","ORFs and domains",[nO?nO+" gEVE ORF"+(nO>1?"s":""):"",nH?nH+" HERVOminer \u2265 81 aa":"",nS?nS+" \u2265 81 aa by scan (no HERVOminer region)":"",nN?nN+" novel \u2265 81 aa (HPRC)":"",nD?nD+" domain"+(nD>1?"s":""):""].filter(Boolean).join(" \u00b7 "));
  const sp=(d.splice||{}).t;
  if(sp&&sp!=="not_assessable") chip("locus","splicing (Snaptron)",sp==="none"?"no qualifying junction":esc(SPLICE_TIER[sp]||sp));
  if(ts&&TM){
    const G=TM.groups; let n=0,dn=0,sn=0,jn=0;
    G.forEach((gr,i)=>{ if(gr[3]<10) return; n++; if(ts.d[i]>=500) dn++; if(gr[4]){ jn++; if(ts.s[i]>=500) sn++; } });
    chip("tissues","primary tissues","detected in "+dn+" of "+n+' groups <span class="m">own sense splicing in '+sn+" of "+jn+"</span>",false,
      "Groups of at least 10 samples in which at least half the samples have the body detected (coverage per base > 1); and, of the groups with junction data, those in which at least half the samples have \u2265 "+TM.splice_min_reads+" own sense split reads.");
    const tv=ts.tv||[]; if(tv.length){ const up=tv.filter(t=>t[2]===1).length, dnn=tv.filter(t=>t[2]===-1).length;
      chip("tissues","tumour vs adjacent normal",(up?"higher in "+up:"")+(up&&dnn?", ":"")+(dnn?"lower in "+dnn:"")+(up||dnn?"":"no change called")+' <span class="m">of '+tv.length+" TCGA projects</span>"); }
  }
  const cc=d.cc||{}, CM=LK.ccle;
  if(CM&&cc.tel) chip("ccle","CCLE cell lines","\u2265 1 TPM in "+(100*cc.tel.n1/CM.n_lines).toFixed(0)+'% <span class="m">Telescope, '+CM.n_lines.toLocaleString()+" lines</span>");
  else if(CM&&cc.bf&&cc.bf.n_body!=null){ const NK=CM.n_lines_kmer||CM.n_lines;
    chip("ccle","CCLE cell lines","body detected in "+(100*cc.bf.n_body/NK).toFixed(0)+'% <span class="m">31-mer, '+NK.toLocaleString()+" lines</span>"); }
  const nSt=new Set(staleRows(d).map(r=>r[0])).size;
  if(nSt) out.push('<a class="chip stale" data-go="stale" title="evidence computed before this locus\u2019s extent or segments last changed; recomputed before release"><span class="k">stale layers</span>'+
    nSt+' <span class="m">computed on an earlier geometry</span></a>');
  return '<div class="glance" id="glance">'+out.join("")+"</div>";
}
/* Section navigation, foldable reference tables and copy buttons, wired after render()
   has written the page. Sections are found from the panel titles, so the bar lists only
   what this locus has. A link is #<locus_uid>/<section>; route() in index.html opens it. */
const SECTIONS=[[/^Inserted element/,"inserted","Element"],[/^Locus map/,"map","Map"],[/^Aliases/,"aliases","Aliases"],
  [/^Locus$/,"locus","Locus & group"],[/^Population structure/,"pop","Population"],
  [/^Transcriptional unit/,"tu","Unit"],[/^CCLE expression/,"ccle","CCLE"],[/^Primary tissues/,"tissues","Tissues"],
  [/^RNA Atlas/,"rna","RNA Atlas"],[/^Transcription initiation/,"tss","TSS & splicing"],[/^Coordinates/,"coords","Coordinates"]];
const FOLDS=/^(Dfam best alignment|gEVE ORFs|HERVarium domains|HERVarium elements|HERVOminer ORFs|Overlapping genes|Segments)/;
const FOLD_OPEN=new Set();
let PENDING_SEC=null;
function decorate(d){
  if(typeof document==="undefined"||!document.querySelectorAll) return;
  const nav=document.getElementById("locnav"), seen=[]; let tables=false;
  document.querySelectorAll("#view .panel").forEach(p=>{
    const h=p.querySelector&&p.querySelector("h2"); if(!h) return;
    const t=(h.firstChild&&h.firstChild.nodeType===3?h.firstChild.textContent:h.textContent).trim();
    const sn=staleNote(d,t); if(sn&&h.insertAdjacentHTML) h.insertAdjacentHTML("afterend",sn);
    const m=SECTIONS.find(x=>x[0].test(t));
    if(m){ p.setAttribute("data-sec",m[1]); seen.push(m); return; }
    if(FOLDS.test(t)||/^(HML-2 provirus|ERV Navigator|Expression of genes|Not present)/.test(t)){
      if(!tables){ tables=true; p.setAttribute("data-sec","tables"); }
      if(FOLDS.test(t)){ const key=t.replace(/\s+\u2014.*$/,"");
        p.classList.add("fold"); if(!FOLD_OPEN.has(key)) p.classList.add("closed");
        h.setAttribute("role","button"); h.setAttribute("tabindex","0"); h.setAttribute("aria-expanded",String(FOLD_OPEN.has(key)));
        h.title="show or hide this table";
        const tog=()=>{ const open=p.classList.toggle("closed")===false; h.setAttribute("aria-expanded",String(open)); if(open) FOLD_OPEN.add(key); else FOLD_OPEN.delete(key); };
        h.onclick=tog; h.onkeydown=e=>{ if(e.key==="Enter"||e.key===" "){ e.preventDefault(); tog(); } }; }
    }
  });
  if(nav){
    nav.innerHTML='<b>'+esc(d.combined_id)+"</b>"+seen.map(m=>'<a data-go="'+m[1]+'">'+esc(m[2])+"</a>").join("")+
      (tables?'<a data-go="tables">Annotation tables</a><a class="sp" id="foldall" title="open or close every annotation table">expand tables</a>':"");
    const fa=document.getElementById("foldall");
    if(fa) fa.onclick=()=>{ const cl=[...document.querySelectorAll("#view .panel.fold")], open=cl.some(p=>p.classList.contains("closed"));
      cl.forEach(p=>{ if(p.classList.contains("closed")===open) p.querySelector("h2").onclick(); }); fa.textContent=open?"collapse tables":"expand tables"; };
  }
  document.querySelectorAll("#view [data-go]").forEach(a=>{ a.onclick=e=>{ if(e&&e.preventDefault) e.preventDefault(); goSection(d,a.getAttribute("data-go")); }; });
  document.querySelectorAll("#view button.cpy").forEach(b=>{ b.onclick=()=>{ const v=b.getAttribute("data-copy"), done=()=>{ b.textContent="copied"; setTimeout(()=>{b.textContent="copy";},1200); };
    if(typeof navigator!=="undefined"&&navigator.clipboard&&navigator.clipboard.writeText) navigator.clipboard.writeText(v).then(done,()=>{}); }; });
  if(PENDING_SEC){ const s=PENDING_SEC; PENDING_SEC=null; goSection(d,s,true); }
}
function goSection(d,sec,quiet){
  const p=document.querySelector('#view [data-sec="'+sec+'"]'); if(!p) return;
  if(p.tagName==="DETAILS") p.open=true;
  if(p.classList.contains("fold")&&p.classList.contains("closed")) p.querySelector("h2").onclick();
  if(p.scrollIntoView) p.scrollIntoView({behavior:quiet?"auto":"smooth",block:"start"});
  if(typeof history!=="undefined"&&history.replaceState) try{ history.replaceState(null,"","#"+d.uid+"/"+sec); }catch(_){}
}
/* CCLE segment shading: log2(fraction + 0.01), rescaled to 0-1, so the low end
   (1 vs 30 of 1,019 lines) is as distinguishable as the high end. 0 lines = outline. */
function ccO(n,NL){
  if(!n) return 0;
  const g=(Math.log2(n/NL+0.01)-Math.log2(0.01))/(Math.log2(1.01)-Math.log2(0.01));
  return 0.12+0.88*Math.max(0,Math.min(1,g));
}
/* CCLE expression panel: two independent readouts of the same 1,019 public CCLE
   RNA-seq runs. Telescope = EM read reassignment (TPM, hg38, Telescope loci only);
   31-mer = presence of locus-unique k-mers in each run (METHODS S17-S20). */
/* Per-tissue bar chart: share of each tissue's CCLE lines meeting a criterion.
   Shared by the Telescope (>= 1 TPM) and 31-mer (body detected) readouts so the
   two use identical axes and encoding. k[i] = lines meeting it in tissue i. */
function tisChart(TIS,k,extra,crit){
  const ML=36, BW=20, CH=64, W=ML+TIS.length*BW+66, H=CH+130, Y=f=>CH-f*CH+4;
  const short={haematopoietic_and_lymphoid_tissue:"blood / lymphoid",central_nervous_system:"CNS",
    upper_aerodigestive_tract:"upper aerodigestive"};
  const axis=[[0,"0"],[0.5,"50%"],[1,"100%"]].map(p=>'<line x1="'+ML+'" y1="'+Y(p[0])+'" x2="'+(ML+TIS.length*BW)+'" y2="'+Y(p[0])+
    '" stroke="var(--axis)" stroke-width="'+(p[0]===0?0.9:0.6)+'"'+(p[0]===0.5?' stroke-dasharray="4,3"':p[0]===1?' stroke-dasharray="1,3"':"")+'/>'+
    '<text x="'+(ML-4)+'" y="'+(Y(p[0])+3.5)+'" font-size="10" fill="var(--mut)" text-anchor="end">'+p[1]+"</text>").join("");
  const bars=TIS.map((T,i)=>{
    const n=T[1], c=k[i]||0, f=n?c/n:0, h=Math.max(f>0?1.5:0,f*CH), X=ML+i*BW, few=n<5;
    const nm=short[T[0]]||T[0].replace(/_/g," ");
    const rows=[["cell lines",n+(few?" (too few for a reliable share)":"")],[crit,c+" ("+(100*f).toFixed(0)+"%)"]]
      .concat((extra?extra(i):[]).filter(r=>r[1]!=null));
    return '<g'+tipA(card(T[0].replace(/_/g," "),rows,"var(--ccle)"))+'><rect x="'+X+'" y="0" width="'+BW+'" height="'+(CH+10)+'" fill="transparent"/>'+
      '<rect x="'+(X+2)+'" y="'+(Y(f)-(f>0&&f*CH<1.5?1.5-f*CH:0))+'" width="'+(BW-4)+'" height="'+h+'" fill="var(--ccle)" rx="1"'+
      (few?' fill-opacity="0.35"':"")+'/>'+
      '<text transform="translate('+(X+BW/2-2)+','+(CH+13)+') rotate(55)" font-size="10" fill="var(--mut)">'+esc(nm)+" ("+n+")</text></g>";
  }).join("");
  return '<svg class="tischart" viewBox="0 0 '+W+' '+H+'" width="100%" style="max-width:'+W+'px">'+axis+bars+"</svg>";
}
/* Primary-tissue panel (tissue_layer.py, METHODS S22). Per group: share of samples with
   the body detected in recount3 coverage (pale bar) and share with >= 3 own SENSE split
   reads in the body from Snaptron (dark bar; junction strand comes from the splice motif,
   so it is the element's own transcription even though these libraries are unstranded).
   Default view: priority comparisons + the locus's strongest groups; toggle: all groups. */
const TS_PRIORITY=[["blood",["GTEx Whole Blood","TCGA LAML tumor","CCLE haematopoietic & lymphoid"]],
  ["lymphoid",["GTEx Spleen","GTEx Cells - EBV-transformed lymphocytes","TCGA DLBC tumor"]],
  ["testis",["GTEx Testis","TCGA TGCT tumor"]]];
const TS_KIND={"GTEx normal":["GTEx normal","var(--cat1)"],"TCGA tumour":["TCGA tumour","var(--cat2)"],
  "TCGA adjacent normal":["TCGA adjacent normal","var(--cat6)"],"TCGA metastatic":["TCGA metastatic","var(--cat4)"],
  "cell line (CCLE)":["CCLE cell lines","var(--ccle)"]};
const TS_TIER={1:["A","own sense splicing up","var(--cat2)"],2:["B","excess over local background up","var(--cat5)"],
  3:["C","host gene / host splicing explains it","var(--cat6)"],4:["D","unresolved","var(--neutral)"]};
let TS_ALL=false;
function tsRows(d,idx,meta,head){
  const ts=d.ts, G=meta.groups, RH=25, LW=226, BW=200, HX=LW+BW+10, HW=36, C1=HX+HW+152, C2=C1+74, C3=C2+62, W=C3+410;
  // value columns (D46): median element RPKM, body exon : other body coverage, highest samples
  const co38=(d.coord||[]).find(c=>c.assembly==="hg38"), hasCov=!!(d.cov&&d.cv&&d.pf&&co38);
  const TTL=((LOOKUP||{}).top_samples||{}).labels||[], TT={}; (d.tt||[]).forEach(e=>{TT[e[0]]=e[1];});
  const fv=v=>v>=100?Math.round(v):v>=10?v.toFixed(0):v.toFixed(1);
  const C=meta.cx||{}, cx=ts.cx, lxOff=!!(cx&&C.primary&&C.primary[cx[0]]==="intronic"&&C.host_orient[cx[1]]==="antisense");
  const rk=v=>v==null?"\u2014":(v/100)<0.1?(v>0?"<0.1":"0"):(v/100).toFixed((v/100)<10?1:0);
  const pc=v=>v==null||v<0?"\u2014":v===0?"0%":v<10?"<1%":Math.round(v/10)+"%";
  const flt=["no unique flank segment \u2014 dominance cannot reject read-through here","upstream flank only","downstream flank only","both flanks"][ts.fl||0];
  let y=16, out='<text x="'+(HX+HW+6)+'" y="10" font-size="10" fill="var(--mut)"><title>share of samples: detected \u00b7 body-dominant \u00b7 local excess \u00b7 own sense splicing</title>det \u00b7 dom \u00b7 local \u00b7 spliced</text>'+
    '<text x="'+C1+'" y="10" font-size="10" fill="var(--mut)">median RPKM</text>'+
    '<text x="'+C2+'" y="10" font-size="10" fill="var(--mut)">exon : rest</text>'+
    '<text x="'+C3+'" y="10" font-size="10" fill="var(--mut)">highest samples (mean coverage / base)</text>';
  for(const blk of idx){
    if(blk[0]){ out+='<text x="0" y="'+(y+12)+'" font-size="11.5" font-weight="600" fill="var(--ink)">'+esc(blk[0])+"</text>"; y+=18; }
    for(const i of blk[1]){
      const g=G[i], dv=ts.d[i], bv=ts.b?ts.b[i]:null, sv=ts.s[i], few=g[3]<10, k=TS_KIND[g[2]]||[g[2],"var(--neutral)"];
      const lv=(ts.lx&&!lxOff)?ts.lx[i]:null, hv=ts.he?ts.he[i]:null;
      const tip=card(g[0],[["kind",k[0]],["samples (coverage)",g[3]+(few?" \u2014 too few for a reliable share":"")],
        ["detected (coverage per base > 1)",pc(dv)],["body-dominant (> 2\u00d7 flanks)",pc(bv)+" \u00b7 "+flt],["samples (junctions)",g[4]||"no junction data"],
        ["\u2265 "+meta.splice_min_reads+" own sense split reads"+(meta.splice_excl?" (unique junctions)":""),pc(sv)],
        ...(ts.sa?[["\u2003including non-unique junctions",pc(ts.sa[i])]]:[]),
        ...(ts.sb?[["\u2003also excluding possibly shared",pc(ts.sb[i])]]:[]),
        ["local excess (\u2265 2\u00d7 flanking background)",lxOff?"not shown: intronic, host antisense (stranded RNA-seq: excess here is host-strand)":ts.lx?pc(lv):"no background window"],
        ["median element / host (RPKM)",rk(ts.em?ts.em[i]:null)+" / "+(ts.hm?rk(ts.hm[i]):"no host gene")],
        ["host expressed (\u2265 1 RPKM)",ts.he?pc(hv):"no host gene"]],k[1]);
      const bar=(v,yy,h,op)=>v>0?'<rect x="'+LW+'" y="'+(y+yy)+'" width="'+Math.max(1.5,BW*v/1000)+'" height="'+h+'" fill="'+k[1]+'" fill-opacity="'+(few?op*0.5:op)+'"/>':"";
      out+='<g'+tipA(tip)+'><rect x="0" y="'+y+'" width="'+W+'" height="'+RH+'" fill="transparent"/>'+
        '<text x="'+(LW-6)+'" y="'+(y+16)+'" font-size="11" text-anchor="end" fill="'+(few?"var(--mut)":"var(--ink)")+'">'+
          esc(g[1])+' <tspan fill="var(--mut)">('+g[3]+")</tspan></text>"+
        '<rect x="'+LW+'" y="'+(y+2)+'" width="'+BW+'" height="'+(RH-4)+'" fill="var(--maptrack)"/>'+
        bar(dv,3,4,0.3)+bar(bv,8,4,0.62)+(lv!=null?(lv>0?'<rect x="'+LW+'" y="'+(y+13)+'" width="'+Math.max(1.5,BW*lv/1000)+'" height="4" fill="none" stroke="'+k[1]+'" stroke-width="1"/>':""):"")+bar(sv,18,4,1)+
        (hv!=null?'<rect x="'+HX+'" y="'+(y+5)+'" width="'+HW+'" height="'+(RH-10)+'" fill="var(--maptrack)"/>'+(hv>0?'<rect x="'+HX+'" y="'+(y+5)+'" width="'+Math.max(1.5,HW*hv/1000)+'" height="'+(RH-10)+'" fill="var(--neutral)"/>':""):"")+
        '<text x="'+(HX+HW+6)+'" y="'+(y+16)+'" font-size="10" fill="var(--mut)">'+pc(dv)+" \u00b7 "+pc(bv)+" \u00b7 "+(lv!=null?pc(lv):"\u2014")+(sv>=0?" \u00b7 "+pc(sv):"")+"</text>"+
        '<text x="'+C1+'" y="'+(y+16)+'" font-size="10.5" fill="var(--ink)">'+rk(ts.em?ts.em[i]:null)+"</text>"+
        '<text x="'+C2+'" y="'+(y+16)+'" font-size="10.5" fill="var(--ink)">'+(()=>{ const er=hasCov?covExonRest(d,co38,i):null;
          return er?(er[1]>0?"\u00d7"+fv(er[0]/er[1]):(er[0]>0?"rest < .01":"\u2014")):"\u2014"; })()+"</text>"+
        '<text x="'+C3+'" y="'+(y+16)+'" font-size="10" fill="var(--ink)">'+(TT[i]?(()=>{ const a=TT[i], o=[];
          for(let q=0;q<a.length;q+=2) o.push(esc(TTL[a[q]])+' <tspan fill="var(--mut)">'+covF(a[q+1]/1000)+"</tspan>");
          return o.join(" \u00b7 "); })():'<tspan fill="var(--mut)">none \u2265 '+(((LOOKUP||{}).top_samples||{}).min||0.3)+"</tspan>")+"</text></g>";
      y+=RH;
    }
    y+=6;
  }
  const ax=[0,0.5,1].map(f=>'<line x1="'+(LW+BW*f)+'" y1="0" x2="'+(LW+BW*f)+'" y2="'+(y-6)+'" stroke="var(--axis)" stroke-width="0.5"'+
    (f===0.5?' stroke-dasharray="3,3"':"")+'/><text x="'+(LW+BW*f)+'" y="'+(y+8)+'" font-size="10" text-anchor="'+(f===1?"end":"middle")+'" fill="var(--mut)">'+
    (f*100)+"%</text>").join("");
  const hax=ts.he?'<text x="'+(HX+HW/2)+'" y="'+(y+8)+'" font-size="10" text-anchor="middle" fill="var(--mut)">host</text>':"";
  return '<svg class="tsbars" viewBox="0 0 '+W+" "+(y+13)+'" width="100%" style="max-width:'+W+'px">'+out+ax+hax+"</svg>";
}
function tsKey(){
  const sw=(op,lab)=>'<span style="display:inline-block;width:22px;height:6px;background:var(--cat1);opacity:'+op+';margin:0 4px 1px 10px;vertical-align:middle"></span>'+lab;
  const ol='<span style="display:inline-block;width:22px;height:5px;border:1px solid var(--cat1);margin:0 4px 1px 10px;vertical-align:middle"></span>local excess';
  const hs='<span style="display:inline-block;width:22px;height:8px;background:var(--neutral);margin:0 4px 1px 10px;vertical-align:middle"></span>host gene expressed';
  return '<div class="note" style="font-style:normal;margin:2px 0 6px">'+sw(0.3,"detected")+sw(0.62,"body-dominant")+ol+sw(1,"own sense splicing")+hs+
    ' <span style="color:var(--mut)">\u00b7 numbers: detected \u00b7 body-dominant \u00b7 local excess \u00b7 spliced</span>'+
    '<br><span style="color:var(--mut)"><b>median RPKM</b>: median element expression in the group (unique segments). '+
    '<b>exon : rest</b>: mean coverage of the locus body\u2019s 100-bp bins that overlap a GENCODE v50 exon over the other body bins (all reads; '+
    '\u2014 = no exon in the body). <b>highest samples</b>: the group\u2019s top three samples by mean coverage per unique body base per 10\u2079 aligned '+
    'bases, listed from 0.3.</span></div>';
}
function tsKeySimple(){
  const sw=(op,h,lab)=>'<span style="display:inline-block;width:22px;height:'+h+'px;background:var(--cat1);opacity:'+op+';margin:0 4px 1px 10px;vertical-align:middle"></span>'+lab;
  return '<div class="note" style="font-style:normal;margin:2px 0 6px">'+sw(0.28,10,"detected (body coverage; includes host and read-through)")+sw(1,6,"element-specific (higher of body-dominant and own sense splicing)")+
    ' <span style="color:var(--mut)">\u00b7 share of the group\u2019s samples; \u201call readouts\u201d shows each readout, RPKM and the highest samples</span></div>';
}
function tsJunctions(d,meta){
  const ja=d.ts.ja; if(!ja||!ja.length||!meta.splice_excl) return "";
  const C=meta.splice_excl.codes, nm=u=>(typeof IDX!=="undefined"&&IDX&&IDX.uid2cid&&IDX.uid2cid[u])||u;   // index not loaded yet: show the uid
  const COL={1:"var(--cat2)",2:"var(--cat2)",3:"var(--cat5)",4:"var(--neutral)"};
  const rows=ja.filter(r=>r[0]>0).map(r=>{
    const part=r[4].length?r[4].map(u=>'<a href="#'+esc(u)+'">'+esc(nm(u))+"</a>").join(", "):"\u2014";
    return '<tr><td style="font-family:ui-monospace,Menlo,monospace;font-size:11.5px">'+esc(r[1])+"</td><td>"+r[2].toLocaleString()+
      " ("+(r[3]<10?"<1":Math.round(r[3]/10))+'%)</td><td><b style="color:'+COL[r[0]]+'">'+esc(C[r[0]])+"</b></td><td>"+part+"</td></tr>";
  }).join("");
  const more=ja.find(r=>r[0]===0), any=ja.some(r=>r[0]<=2&&r[0]>0);
  return '<details class="tsja"'+(any?" open":"")+'><summary><b>Non-unique own-strand junctions</b> \u2014 '+
    (any?"excluded from the splicing share":"kept, flagged")+"</summary>"+
    '<table class="t tsjat"><tr><th>junction (hg38)</th><th>split reads (share of locus)</th><th>flag</th><th>also at</th></tr>'+rows+"</table>"+
    (more?'<div class="note">+ '+more[2]+" more flagged junctions.</div>":"")+
    '<div class="note">Junctions whose 50 bases around the splice site match another junction within 2 mismatches. '+
    "<b>Shared between loci</b>: identical sequence, and the reads split between the positions in the same ratio in every tissue, as the aligner would split one read pool. "+
    "<b>Same reads counted at another locus</b>: identical per-sample read counts at both. "+
    "Both are left out of the splicing share; for reads counted twice inside this locus (tandem copies) one copy is kept. "+
    "<b>Possibly shared</b> (kept): identical sequence with a tissue-dependent split, or 1\u20132 mismatches with a stable split.</div></details>";
}
function tsHost(d,meta){
  const hg=d.ts.hg; if(!hg) return "";
  const r=hg[2], hi=r!=null&&r>=100*((meta.host||{}).rho_flag||0.5);
  const nm=esc(hg[1])+(hg[1]!==hg[0].split(".")[0]?' <span style="color:var(--mut)">('+esc(hg[0].split(".")[0])+")</span>":"");
  const rt=r==null?"not defined (no variation)":"\u03c1 = "+(r/100).toFixed(2);
  return '<div class="'+(hi?"tsflag":"note")+'" style="'+(hi?"":"font-style:normal;margin:2px 0 6px")+'">'+(hi?"<b>Element coverage follows its host gene.</b> ":"")+
    "Host gene (GENCODE v50, exons outside HERVs): "+nm+". Element vs host across samples, ranked within each group: "+rt+"."+
    (hi?" Detection here largely tracks host transcription; body dominance and own splicing are the element-specific readouts.":"")+"</div>";
}
function tsChart(d){
  const meta=(LOOKUP||{}).tissue, ts=d.ts, G=meta.groups, gi={}; G.forEach((g,i)=>gi[g[0]]=i);
  if(!TS_ALL){
    const used=new Set(), blocks=TS_PRIORITY.map(p=>[p[0],p[1].filter(n=>n in gi).map(n=>(used.add(gi[n]),gi[n]))]);
    const top=G.map((g,i)=>[ts.d[i],i]).filter(r=>!used.has(r[1])&&G[r[1]][3]>=10&&r[0]>0).sort((a,b)=>b[0]-a[0]).slice(0,6).map(r=>r[1]);
    if(top.length) blocks.push(["highest for this locus (groups of \u2265 10)",top]);
    return (TS_VIEW==="simple"?tsRowsSimple:tsRows)(d,blocks,meta);
  }
  const order=["GTEx normal","TCGA tumour","TCGA adjacent normal","TCGA metastatic","cell line (CCLE)"];
  const blocks=order.map(k=>[(TS_KIND[k]||[k])[0],G.map((g,i)=>[g,i]).filter(r=>r[0][2]===k).sort((a,b)=>a[0][1].localeCompare(b[0][1])).map(r=>r[1])]).filter(b=>b[1].length);
  const RR=TS_VIEW==="simple"?tsRowsSimple:tsRows;
  return '<div class="tsall">'+RR(d,blocks.slice(0,1),meta)+RR(d,blocks.slice(1),meta)+"</div>";
}
function tsContext(d,meta){
  const ts=d.ts, C=meta.cx||{}, cx=ts.cx;
  const fl=ts.fl||0;
  const genes=cx&&cx[6]?cx[6].split("|").map(g=>esc(g)).join(", "):"";
  // Stranded evidence is stated once, by tsStrand() below (S32 pilot on the D48 loci); the
  // 2026-10 ENCODE values (ts.en, v2 segments, masked where segments changed) are no longer shown.
  const enc="";
  const flank=fl===0?" This locus has no unique flank segment, so body dominance cannot reject read-through here.":"";
  const box=(title,body)=>'<div class="tsflag"><b>'+title+"</b> "+body+"</div>";
  if(!cx) return "";
  const prim=C.primary[cx[0]], hor=C.host_orient[cx[1]], xcl=C.exonic_class[cx[2]], sup=C.support[cx[3]], gcl=C.gclass[cx[4]], own=cx[7]===1;
  const READS="Unstranded detection (pale bars) counts every read over the element\u2019s unique sequence, so it records host transcription here as well. "+
    "Body dominance and own sense splicing are the more element-specific readouts.";
  if(prim==="intronic"){
    const hs={same:"on the element\u2019s strand",antisense:"on the opposite strand",both:"on both strands"}[hor];
    let why=hor==="same"?" Because the host is transcribed on the element\u2019s own strand, stranded data cannot separate the two here either.":
            hor==="antisense"?" Stranded RNA-seq separates the two here; see below.":"";
    return box("Intronic locus \u2014 detection is not element-specific.","It lies in an intron of "+(genes||"a host gene")+" ("+esc(gcl)+"), transcribed "+hs+
      ", with no exon of any GENCODE v50 transcript over it. Detection at intronic loci follows each sample\u2019s intronic RNA content (host pre-mRNA, retained introns) "+
      "and varies across tissues for that reason. "+READS+why+flank);
  }
  if(prim==="exonic"){
    const sup_={canonical:"a canonical (MANE / Ensembl) transcript",basic:"a basic transcript",long_read:"long-read (TAGENE) models only",other:"other transcript models"}[sup]||"";
    const what={ltr_driven_chimeric:"a transcript starts in this element\u2019s LTR and continues into exons outside it (LTR-driven, chimeric)",
      ltr_driven_contained:"a transcript starts in this element\u2019s LTR and stays within it (LTR-driven, contained)",
      internal_initiated_chimeric:"a transcript starts inside this element (not in an LTR) and continues into exons outside it",
      internal_initiated_contained:"a transcript starts inside this element and stays within it",
      exonised:"the element lies in an exon of a transcript that starts elsewhere",
      antisense_only:"only antisense transcripts have exons over the element"}[xcl];
    const tail=" ("+esc(gcl)+(genes?": "+genes:"")+(sup_?"; "+sup_:"")+")."+(cx[5]?" It is part of a protein-coding gene\u2019s MANE Select exon.":"");
    if(own) return '<div class="note" style="margin:4px 0 8px">GENCODE v50 annotates this element as its own gene model'+tail.replace(/\.$/,"")+
      ". Detection here is the element\u2019s transcription."+enc+flank+"</div>";
    if(xcl==="exonised"||xcl==="antisense_only")
      return box("Exonic in a "+(xcl==="exonised"?"host":"antisense")+" transcript \u2014 detection may be host signal.","GENCODE v50: "+what+tail+" "+READS+enc+flank);
    return '<div class="note" style="margin:4px 0 8px">GENCODE v50: '+what+tail+enc+flank+"</div>";
  }
  return '<div class="note" style="margin:4px 0 8px">Intergenic: no GENCODE v50 transcript spans the element.'+flank+"</div>";
}
/* Stranded pilot and long reads (S32, D54): one block under the context note. se = [ENCODE own-strand
   tracks, Blueprint normal, Blueprint malignant, own-strand share %, log2 own body/flank x100,
   long-read element-like reads, long-read samples, candidate]. */
function tsStrand(d){
  const LK=(typeof LOOKUP!=="undefined"&&LOOKUP)||{}, M=LK.strand, se=d.se;
  if(!M) return "";
  const src=M.encode_experiments+" ENCODE tissue experiments and "+(M.blueprint_normal+M.blueprint_malignant)+" Blueprint blood samples ("+M.blueprint_malignant+" malignant)";
  if(!se) return '<div class="note" style="margin:0 0 8px">Stranded pilot ('+src+"): no own-strand signal over this element; no element-like long reads ("+M.longread_runs+" runs).</div>";
  const call=se[0]>=2||se[1]+se[2]>=2, lx=se[4]==null?null:2**(se[4]/100);
  const parts=["own-strand expressed in "+se[0]+" ENCODE, "+se[1]+" normal and "+se[2]+" malignant Blueprint samples"+(call?"":" (below the \u2265 2-sample call)"),
    se[3]!=null?se[3]+"% of the stranded signal over the element is on its own strand":"",
    lx!=null?"own-strand signal over the element is "+lx.toFixed(1)+"\u00d7 that 2\u201310 kb either side ("+(lx>4?"local to the element":lx>2?"partly local":"a transcript running through the region")+")":"",
    se[5]?se[5]+" element-like long read"+(se[5]>1?"s":"")+" on its own strand (contained in or ending in the element; "+se[6]+" sample"+(se[6]>1?"s":"")+")":"no element-like long reads"].filter(Boolean);
  if(se[7]) return '<div class="tsfind"><b>\u2605 Element-strand candidate.</b> This intronic element sits antisense to its host\u2019s transcription, so unstranded '+
    "detection above reflects the host. Stranded RNA-seq shows its own strand: "+parts.join("; ")+". One of "+M.n_candidates+" such loci in the catalog \u2014 "+
    'worth a closer look (<a href="#browse?esc=1">list all</a>). Source: '+src+".</div>";
  return '<div class="note" style="margin:0 0 8px">Stranded pilot ('+src+"; "+M.longread_runs+" long-read runs): "+parts.join("; ")+".</div>";
}
function tsTvn(d,meta){
  const tv=d.ts.tv; if(!tv||!tv.length) return "";
  const rows=tv.slice().sort((a,b)=>b[1]-a[1]).map(t=>{
    const p=meta.projects[t[0]], call=t[2]===1?"higher in tumour":t[2]===-1?"lower in tumour":"\u2014", tr=TS_TIER[t[3]];
    const w=Math.min(60,Math.abs(t[1])/10*20), col=tr?tr[2]:"var(--neutral)";
    const bar='<svg width="130" height="10"><line x1="65" y1="0" x2="65" y2="10" stroke="var(--axis)" stroke-width="0.6"/>'+
      '<rect x="'+(t[1]<0?65-w:65)+'" y="2" width="'+Math.max(1,w)+'" height="6" fill="'+col+'"'+(t[2]===0?' fill-opacity="0.35"':"")+"/></svg>";
    return "<tr><td>"+esc(p[0])+' <span class="note" style="font-style:normal">('+p[1]+")</span></td><td>"+(t[1]>0?"+":"")+(t[1]/10).toFixed(1)+
      "</td><td>"+bar+"</td><td>"+call+"</td><td>"+(tr?'<b style="color:'+tr[2]+'">'+tr[0]+"</b> "+esc(tr[1]):"")+"</td></tr>";
  }).join("");
  return '<h3 style="margin-top:12px">Tumour vs matched adjacent normal (TCGA)</h3><table class="t tstvn"><tr><th>project (pairs)</th>'+
    "<th>log\u2082 change</th><th></th><th>call (q &lt; 0.01, \u2265 2-fold)</th><th>evidence for the change</th></tr>"+rows+"</table>"+
    how("How the evidence tiers are defined",'Mean paired change in body coverage, unadjusted. Evidence: <b>A</b> the element\u2019s own sense splicing also rises; '+
    "<b>B</b> its excess over flanking exon-free sequence rises (not used for intronic elements antisense to the host, where stranded RNA-seq "+
    "shows that excess is host-strand); <b>C</b> the host gene or junctions spanning the element rise by at least half as much; "+
    "<b>D</b> none of these.")+
    '<div class="note">Tumours carry more intronic RNA than their normals in most projects (intron retention), so a gain without A or B '+
    "may be host transcription.</div>";
}
/* ---- Expression clarity (prototype 2026-11-30) ------------------------------------------------------------
   "Expressed in tissue X" is read here as a ladder of evidence per tissue group (>= 10 samples), strongest first:
     element-specific  at least half the samples show own sense splicing OR a body-dominant profile
     local excess      at least half the samples show body coverage >= 2x flanking exon-free sequence (not used for
                       intronic loci antisense to the host: stranded data puts that excess on the host strand)
     detected only     at least half the samples have the body detected, nothing more specific
     not detected
   TS_VIEW "simple" draws two readouts per group (detected; the higher of body-dominant and own splicing);
   "full" is the original four-readout chart with RPKM, exon : rest and top samples. */
let TS_VIEW="simple", TS_SUMMARY=true;
const TS_LADDER=[["element-specific","own sense splicing or body-dominant in \u2265 half the samples","var(--cat2)",1],
  ["local excess","body \u2265 2\u00d7 nearby exon-free sequence in \u2265 half the samples","var(--cat5)",0.75],
  ["detected only","body detected in \u2265 half the samples, nothing more specific \u2014 may be host or read-through","var(--cat1)",0.35],
  ["not detected","",null,0]];
function tsTier(d,meta,i){
  const ts=d.ts, C=meta.cx||{}, cx=ts.cx, lxOff=!!(cx&&C.primary&&C.primary[cx[0]]==="intronic"&&C.host_orient[cx[1]]==="antisense");
  if((ts.s[i]>=500)||(ts.b&&ts.b[i]>=500)) return 0;
  if(ts.lx&&!lxOff&&ts.lx[i]>=500) return 1;
  if(ts.d[i]>=500) return 2;
  return 3;
}
function tsSummary(d,meta){
  const G=meta.groups, ts=d.ts, by=[[],[],[],[]];
  G.forEach((g,i)=>{ if(g[3]>=10) by[tsTier(d,meta,i)].push(i); });
  const n=by.reduce((a,b)=>a+b.length,0), pc=v=>Math.round(v/10)+"%";
  const top=(ix,f)=>ix.slice().sort((a,b)=>f(b)-f(a)).slice(0,4).map(i=>esc(G[i][1])+' <span class="m">'+pc(f(i))+"</span>").join(", ");
  const es=i=>Math.max(ts.s[i]||0,ts.b?ts.b[i]||0:0);
  const C=meta.cx||{}, cx=ts.cx, prim=cx&&C.primary?C.primary[cx[0]]:null;
  // inside a host (or antisense) exon, body dominance and in-body junctions can be the host exon's own signal
  const hostExon=prim==="exonic"&&cx[7]!==1&&["exonised","antisense_only"].includes(C.exonic_class[cx[2]]);
  const lab0=hostExon?"body-dominant or spliced, but the element lies in a host exon, so this may be host signal":"element-specific";
  const ctx=prim==="intronic"?" This locus is intronic, so detection alone mostly follows the host gene\u2019s pre-mRNA.":
            (prim==="exonic"&&!(cx[7]===1))?" This locus sits in exons of a host or antisense transcript, so detection alone may be host signal.":"";
  const line=(k,txt)=>'<div class="tsl"><span class="tsdot" style="background:'+(TS_LADDER[k][2]||"#fff")+";opacity:"+(TS_LADDER[k][3]||1)+(TS_LADDER[k][2]?"":";border:1px solid var(--axis)")+'"></span>'+txt+"</div>";
  // (the binary one-square-per-group strip that stood here was replaced by tsStrip, card DB-11 a)
  return '<div class="tssum"><div class="tshead"><b>Where is this element expressed?</b> Tissue groups of \u2265 10 samples ('+n+"), by the strongest evidence in at least half of the group\u2019s samples:</div>"+
    line(0,"<b>"+by[0].length+"</b> "+lab0+(by[0].length?": "+top(by[0],es):"")+(by[0].length>4?" \u2026":""))+
    line(1,"<b>"+by[1].length+"</b> local excess only"+(by[1].length?": "+top(by[1],i=>ts.lx[i]):""))+
    line(2,"<b>"+by[2].length+"</b> detected only"+(by[2].length?' <span class="m">(may be host or read-through transcription)</span>':""))+
    line(3,"<b>"+by[3].length+"</b> not detected")+
    (ctx?'<div class="note" style="margin:3px 0 0">'+ctx.trim()+"</div>":"")+
    "</div>";
}
/* Two readouts per group: detected (pale) and element-specific (dark = higher of body-dominant and own splicing). */
function tsRowsSimple(d,idx,meta){
  const ts=d.ts, G=meta.groups, RH=20, LW=226, BW=260, W=LW+BW+240;
  const pc=v=>v==null||v<0?"\u2014":v===0?"0%":v<10?"<1%":Math.round(v/10)+"%";
  let y=16, out='<text x="'+(LW+BW+10)+'" y="10" font-size="10" fill="var(--mut)">detected \u00b7 element-specific</text>';
  for(const blk of idx){
    if(blk[0]){ out+='<text x="0" y="'+(y+12)+'" font-size="11.5" font-weight="600" fill="var(--ink)">'+esc(blk[0])+"</text>"; y+=18; }
    for(const i of blk[1]){ const g=G[i], few=g[3]<10, k=TS_KIND[g[2]]||[g[2],"var(--neutral)"];
      const dv=ts.d[i], ev=Math.max(ts.s[i]||0,ts.b?ts.b[i]||0:0), t=tsTier(d,meta,i);
      const tip=card(g[0],[["samples",g[3]+(few?" \u2014 too few for a reliable share":"")],["evidence",TS_LADDER[t][0]],["detected",pc(dv)],
        ["body-dominant",ts.b?pc(ts.b[i]):"\u2014"],["own sense splicing",ts.s[i]>=0?pc(ts.s[i]):"no junction data"]],k[1]);
      out+='<g'+tipA(tip)+'><rect x="0" y="'+y+'" width="'+W+'" height="'+RH+'" fill="transparent"/>'+
        '<text x="'+(LW-6)+'" y="'+(y+14)+'" font-size="11" text-anchor="end" fill="'+(few?"var(--mut)":"var(--ink)")+'">'+esc(g[1])+' <tspan fill="var(--mut)">('+g[3]+")</tspan></text>"+
        '<rect x="'+LW+'" y="'+(y+3)+'" width="'+BW+'" height="'+(RH-6)+'" fill="var(--maptrack)"/>'+
        (dv>0?'<rect x="'+LW+'" y="'+(y+3)+'" width="'+Math.max(1.5,BW*dv/1000)+'" height="'+(RH-6)+'" fill="'+k[1]+'" fill-opacity="'+(few?0.15:0.28)+'"/>':"")+
        (ev>0?'<rect x="'+LW+'" y="'+(y+7)+'" width="'+Math.max(1.5,BW*ev/1000)+'" height="'+(RH-14)+'" fill="'+k[1]+'" fill-opacity="'+(few?0.5:1)+'"/>':"")+
        '<text x="'+(LW+BW+10)+'" y="'+(y+14)+'" font-size="10.5" fill="var(--ink)">'+pc(dv)+' <tspan fill="var(--mut)">\u00b7</tspan> '+pc(ev)+"</text></g>";
      y+=RH; }
    y+=6; }
  const ax=[0,0.5,1].map(f=>'<line x1="'+(LW+BW*f)+'" y1="0" x2="'+(LW+BW*f)+'" y2="'+(y-6)+'" stroke="var(--axis)" stroke-width="0.5"'+(f===0.5?' stroke-dasharray="3,3"':"")+
    '/><text x="'+(LW+BW*f)+'" y="'+(y+8)+'" font-size="10" text-anchor="'+(f===1?"end":"middle")+'" fill="var(--mut)">'+(f*100)+"%</text>").join("");
  return '<svg class="tsbars" viewBox="0 0 '+W+" "+(y+13)+'" width="100%" style="max-width:'+W+'px">'+out+ax+"</svg>";
}
/* ---- Tissue strip (card DB-11 a, 2026-12-01) --------------------------------------------------------------
   One labelled block per sample kind; one column per tissue group, ordered by organ (TS_ORGANS maps GTEx tissue names
   and TCGA project codes to 32 organs, page-side), same order in every block; three graded rows per column: detected,
   body-dominant, own sense splicing (>= splice_min_reads split reads on the element's strand with an end in the element).
   Fill opacity = 0.12 + 0.88 x share of the group's samples. Hovering a column highlights that organ in every block. */
let TS_BARS=false;
const TS_ORGANS=[["Brain",/Brain - |TCGA (GBM|LGG) /],["Pituitary",/Pituitary/],["Eye",/TCGA UVM /],["Head & neck",/Salivary|TCGA HNSC /],
  ["Thyroid",/Thyroid|TCGA THCA /],["Thymus",/TCGA THYM /],["Lung",/GTEx Lung|TCGA LU(AD|SC) /],["Pleura",/TCGA MESO /],["Breast",/Breast|TCGA BRCA /],
  ["Heart",/Heart/],["Arteries",/Artery/],["Esophagus",/Esophagus|TCGA ESCA /],["Stomach",/GTEx Stomach|TCGA STAD /],["Small intestine",/Small Intestine/],
  ["Colon & rectum",/Colon|TCGA (COAD|READ) /],["Liver & bile duct",/GTEx Liver|TCGA (LIHC|CHOL) /],["Pancreas",/Pancreas|TCGA PAAD /],
  ["Kidney",/Kidney|TCGA (KIRC|KIRP|KICH) /],["Adrenal",/Adrenal|TCGA (ACC|PCPG) /],["Bladder",/Bladder|TCGA BLCA /],["Prostate",/Prostate|TCGA PRAD /],
  ["Testis",/Testis|TCGA TGCT /],["Ovary & fallopian tube",/Ovary|Fallopian|TCGA OV /],["Uterus",/Uterus|TCGA (UCEC|UCS) /],["Cervix & vagina",/Cervix|Vagina|TCGA CESC /],
  ["Skin",/Skin|TCGA SKCM /],["Adipose",/Adipose/],["Muscle & soft tissue",/Muscle|TCGA SARC /],["Nerve",/Nerve/],
  ["Blood",/Whole Blood|Leukemia cell line|TCGA LAML |CCLE haematopoietic/],["Lymphoid",/Spleen|EBV|TCGA DLBC /],["Cultured cells",/Cultured fibroblasts|^CCLE$/]];
// shared by the tissue and RNA Atlas strips: consecutive items with the same key form a section;
// sections are separated by a gap and labelled underneath on up to three staggered lines.
const RUN_GAP=4;
function runLayout(keys,x0,cw){ const xs=[], runs=[]; let x=x0;
  keys.forEach((k,j)=>{ if(j>0&&k!==keys[j-1]) x+=RUN_GAP; if(j===0||k!==keys[j-1]) runs.push({k,a:x}); xs.push(x); runs[runs.length-1].b=x+cw-1; x+=cw; });
  return {xs,runs,end:x}; }
function runLabels(runs,y,names,attr){ const ends=[-1e9,-1e9,-1e9]; let out="", used=1, xmax=0;
  runs.forEach(r=>{ const nm=names(r.k), at=attr?attr(r.k):"";
    out+='<line'+at+' x1="'+r.a+'" y1="'+(y+1)+'" x2="'+r.b+'" y2="'+(y+1)+'" stroke="var(--axis)" stroke-width="1.2"><title>'+esc(nm[0])+"</title></line>";
    let done=false;
    for(const t of nm){ const w=t.length*5.1+2; for(let row=0;row<3&&!done;row++){ if(r.a>=ends[row]+6){
      if(row) out+='<line'+at+' x1="'+(r.a+0.5)+'" y1="'+(y+1)+'" x2="'+(r.a+0.5)+'" y2="'+(y+3+row*9)+'" stroke="var(--line)" stroke-width="0.8"/>';
      out+='<text'+at+' x="'+r.a+'" y="'+(y+10+row*9)+'" font-size="8.5" fill="var(--mut)">'+esc(t)+"<title>"+esc(nm[0])+"</title></text>";
      ends[row]=r.a+w; xmax=Math.max(xmax,r.a+w); used=Math.max(used,row+1); done=true; } } if(done) break; } });
  return [out,10+(used-1)*9,xmax]; }
const TS_SHORT=["Brain","Pit.","Eye","H&N","Thyr.","Thym.","Lung","Pleura","Breast","Heart","Art.","Esoph.","Stom.","SI","Colon","Liver","Panc.","Kidney","Adr.","Bladder","Prost.","Testis","Ovary","Uterus","Cervix","Skin","Adip.","Muscle","Nerve","Blood","Lymph.","Cult."];
const TS_BLOCKS=[["GTEx normal","GTEx normal"],["TCGA adjacent normal","TCGA adjacent normal"],["TCGA tumour","TCGA tumour"],["TCGA metastatic","TCGA metastatic"],["cell line (CCLE)","CCLE cell lines"]];
const TS_READ=[["detected","#0072B2"],["body-dominant","#009E73"],["own splicing","#D55E00"]];
function tsOrgan(name){ for(let i=0;i<TS_ORGANS.length;i++) if(TS_ORGANS[i][1].test(name)) return i; return 99; }
// tissue strip: one block per sample kind, one column per tissue group (ordered by organ, same order in every block),
// three graded rows = share of the group's samples with each readout; hovering a column highlights that organ everywhere.
function tsStrip(d,meta){
  const G=meta.groups, ts=d.ts, pc=v=>v==null||v<0?"\u2014":v===0?"0%":v<10?"<1%":Math.round(v/10)+"%";
  const oname=o=>o===99?["other","other"]:[TS_ORGANS[o][0],TS_SHORT[o]];
  const CW=9, CH=8, LW=110; let y=0, out="", Wmax=0;
  for(const [kind,title] of TS_BLOCKS){
    const ix=G.map((g,i)=>i).filter(i=>G[i][2]===kind).sort((a,b)=>tsOrgan(G[a][0])-tsOrgan(G[b][0])||G[a][1].localeCompare(G[b][1])); if(!ix.length) continue;
    const L=runLayout(ix.map(i=>tsOrgan(G[i][0])),LW,CW);
    out+='<text x="0" y="'+(y+10)+'" font-size="11" font-weight="600" fill="var(--ink)">'+esc(title)+' <tspan fill="var(--mut)" font-weight="400">('+ix.length+")</tspan></text>";
    y+=14;
    TS_READ.forEach((r,q)=>out+='<text x="'+(LW-6)+'" y="'+(y+q*(CH+1)+6.8)+'" font-size="8.5" text-anchor="end" fill="var(--mut)">'+r[0]+"</text>");
    ix.forEach((i,j)=>{ const g=G[i], o=tsOrgan(g[0]), few=g[3]<10, cx=L.xs[j];
      const vals=[ts.d[i], ts.b?ts.b[i]:null, g[4]?ts.s[i]:null];
      const tip=card(g[0],[["organ",oname(o)[0]+" \u00b7 "+g[2]],
        ["detected (coverage per base > 1)",pc(vals[0])+" of "+g[3]+" samples"],
        ["body-dominant (> 2\u00d7 each flank)",vals[1]==null?"\u2014":pc(vals[1])+" of "+g[3]+" samples"],
        ["own sense splicing (\u2265 "+meta.splice_min_reads+" split reads, an end in the element)",g[4]&&vals[2]!=null&&vals[2]>=0?pc(vals[2])+" of "+g[4]+" samples with junction data":"no junction data"],
        ...(ts.he?[["host gene expressed (\u2265 1 RPKM)",pc(ts.he[i])+" of "+g[3]+" samples"]]:[]),
        ...(few?[["note","fewer than 10 samples \u2014 shares are unreliable"]]:[])],"var(--ink)");
      let c='<g data-org="'+o+'"'+tipA(tip)+'><rect x="'+(cx-0.5)+'" y="'+(y-0.5)+'" width="'+CW+'" height="'+(3*(CH+1))+'" fill="#fff"'+(few?' stroke="var(--axis)" stroke-width="0.7" stroke-dasharray="1.5,1.2"':' stroke="none"')+"/>";
      vals.forEach((v,q)=>{ const yy=y+q*(CH+1);
        if(v==null||v<0) c+='<rect x="'+cx+'" y="'+yy+'" width="'+(CW-1)+'" height="'+CH+'" fill="#e4e4ea"/>';
        else c+='<rect x="'+cx+'" y="'+yy+'" width="'+(CW-1)+'" height="'+CH+'" fill="'+(v>0?TS_READ[q][1]:"#fff")+'"'+(v>0?' fill-opacity="'+(0.12+0.88*v/1000).toFixed(2)+'"':' stroke="var(--line)" stroke-width="0.6"')+"/>"; });
      out+=c+"</g>"; });
    y+=3*(CH+1);
    const [lab,lh,lx]=runLabels(L.runs,y,oname,k=>' data-org="'+k+'"'); out+=lab;
    Wmax=Math.max(Wmax,L.end,lx); y+=lh+10; }
  const sw=(col,lab)=>'<span style="display:inline-block;width:30px;height:8px;margin:0 4px 0 10px;vertical-align:0;background:linear-gradient(90deg,'+col+'22,'+col+')"></span>'+lab;
  const key='<div class="note" style="font-style:normal;margin:2px 0 6px">Share of the group\u2019s samples:'+TS_READ.map(r=>sw(r[1],r[0])).join("")+
    ' <span class="m">\u00b7 one column per tissue group, ordered by organ (same order in every block); grey = no junction data; dashed = fewer than 10 samples; hover a column for values and sample counts, and to highlight that organ in every block</span></div>';
  return key+'<svg class="tsstrip" viewBox="0 0 '+Wmax+" "+y+'" width="100%" style="max-width:'+Wmax+'px">'+out+"</svg>";
}
if(typeof document!=="undefined") document.addEventListener("mouseover",e=>{
  const g=e.target&&e.target.closest?e.target.closest("svg.tsstrip [data-org]"):null;
  document.querySelectorAll("svg.tsstrip.hl").forEach(s=>{ if(!g||!s.contains(g)) s.classList.remove("hl"); });
  if(!g) return; const s=g.closest("svg"), o=g.getAttribute("data-org"); s.classList.add("hl");
  s.querySelectorAll("[data-org]").forEach(x=>x.classList.toggle("on",x.getAttribute("data-org")===o)); });
function tissuePanel(d){
  const meta=(LOOKUP||{}).tissue; if(!meta||!d.ts) return "";
  return '<div class="panel" id="tspanel"><h2>Primary tissues \u2014 TCGA, GTEx and CCLE (recount3, Snaptron)'+
    '<span class="dlbtns"><button class="ucsc tsbars'+(TS_BARS?" on":"")+'" title="bar charts per tissue group (priority groups, all groups, all readouts)">bar charts</button>'+
    (TS_BARS?'<button class="ucsc tsv'+(TS_ALL?"":" on")+'" data-ts="0">priority groups</button>'+
    '<button class="ucsc tsv'+(TS_ALL?" on":"")+'" data-ts="1">all '+meta.groups.length+" groups</button>"+
    '<button class="ucsc tsview'+(TS_VIEW==="full"?" on":"")+'" title="show all four readouts per group, with median RPKM, exon : rest and the highest samples">all readouts</button>':"")+dlt("tissues","TSV","every value in this panel for all "+meta.groups.length+" groups, plus the tumour vs normal table")+"</span></h2>"+
    (TS_SUMMARY?tsSummary(d,meta):"")+tsStrip(d,meta)+tsContext(d,meta)+tsStrand(d)+tsHost(d,meta)+
    (TS_BARS?(TS_VIEW==="simple"?tsKeySimple():tsKey())+'<div id="tschart">'+tsChart(d)+"</div>":"")+tsJunctions(d,meta)+
    how("How to read the strip, bars and numbers","<b>Strip</b>: one block per sample kind (GTEx normal, TCGA adjacent normal, TCGA tumour, TCGA metastatic, CCLE), one column per tissue group, ordered by organ in the same order in every block (GTEx tissues and TCGA projects are mapped to the organ they come from; organs are labelled under each block). The three rows of a column are the shares of the group\u2019s samples with the body detected, body-dominant, and with own sense splicing, darker for a larger share; hover a column for the shares with their sample counts and to highlight that organ in every block. A dashed column has fewer than 10 samples; a grey cell means the group has no junction data. Bars per group (behind \u201cbar charts\u201d): share of samples with the body <b>detected</b> (recount3 coverage over the locus\u2019s unique segments, coverage per base (cpb) > 1); share <b>body-dominant</b> (detected, and mean coverage over the body more than twice that over each unique flank, which rejects read-through from surrounding transcription); share with \u2265 "+meta.splice_min_reads+" split reads on the element\u2019s own strand with an end in its body "+
    "(Snaptron; summed over its junctions; junctions that cannot be assigned to one locus are left out \u2014 see the list below the chart). <b>Local excess</b> (outlined): detected, and body coverage at least twice that of exon-free sequence 2\u201310 kb either side; not shown for intronic elements antisense to their host, where stranded RNA-seq puts that excess on the host strand. <b>Host</b> (grey, right): share of samples expressing the host gene (GENCODE v50 exons outside HERVs, \u2265 1 RPKM). Numbers: detected \u00b7 body-dominant \u00b7 local excess \u00b7 spliced. Samples in brackets; grey labels have fewer than 10. "+
    meta.excluded_samples+" samples without a tissue label or with very low coverage are excluded. Detection in intron-rich samples partly reflects host pre-mRNA; own splicing does not. "+
    "The bar charts draw two readouts per group: <b>detected</b>, and <b>element-specific</b> = the higher of body-dominant and own sense splicing; \u201call readouts\u201d shows each readout with RPKM, exon : rest and the highest samples. "+
    "The summary at the top counts groups of \u2265 10 samples by the strongest of these readouts reached by at least half the group\u2019s samples.")+
    tsTvn(d,meta)+"</div>";
}
function cclePanel(d){
  const cc=d.cc||{}, meta=(LOOKUP||{}).ccle; if(!meta||(!cc.tel&&!cc.bf)) return "";
  const NL=meta.n_lines, NK=meta.n_lines_kmer||NL,
    pctN=(n,D)=>n==null?"\u2014":n.toLocaleString()+" ("+(100*n/D).toFixed(n&&100*n/D<1?1:0)+"%)",
    pct=n=>pctN(n,NL), pctK=n=>pctN(n,NK);
  let tel="", telChart='<div></div>', kmChart='<div></div>';
  if(cc.tel){
    const t=cc.tel, TIS=meta.tissues;
    const chart=tisChart(TIS,t.tis.map(v=>v[2]),i=>[["at \u2265 1 TPM",null],["median TPM",t.tis[i][0]],["max TPM",t.tis[i][1]]],"at \u2265 1 TPM");
    tel='<div><h3>Telescope (TPM, hg38)</h3><div class="note" style="margin:-2px 0 4px">RetroelementDB quantification (Russ &amp; Iordanskiy, <i>Mobile DNA</i> 2025)</div><dl class="kv">'+kv("feature",t.id)+kv("max TPM",t.mx)+kv("median TPM",t.md)+
      kv("lines \u2265 0.1 TPM",pct(t.n01))+kv("lines \u2265 1 TPM",pct(t.n1))+kv("lines \u2265 10 TPM",pct(t.n10))+"</dl>"+
      (t.top.length?'<table class="cctop">'+t.top.map(r=>"<tr><td>"+esc(r[0])+'</td><td class="note" style="font-style:normal">'+
        esc(r[1].replace(/_/g," "))+"</td><td>"+r[2]+" TPM</td></tr>").join("")+"</table>":"")+
      "</div>";
    telChart='<div><div class="note" style="margin-top:2px">Telescope: share of each tissue\u2019s cell lines at \u2265 1 TPM '+
      '(number of lines in brackets; pale = fewer than 5)</div>'+chart+"</div>";
  } else tel='<div><h3>Telescope (TPM, hg38)</h3><div class="note">not a Telescope locus \u2014 Telescope\u2019s '+
    "annotation covers 14,968 HERV loci; this one is outside it</div></div>";
  let km="";
  const bf=cc.bf;
  if(bf&&bf.n_body!=null){
    const f5=bf.oriented?"5\u2032":"left", f3=bf.oriented?"3\u2032":"right";
    km='<div><h3>31-mer (locus-unique k-mers, '+esc(cc.asm)+')</h3><dl class="kv">'+
      kv("body detected in",pctK(bf.n_body))+
      kv(f5+" flank detected in",bf.n_5==null?"no unique flank segment":pctK(bf.n_5))+
      kv(f3+" flank detected in",bf.n_3==null?"no unique flank segment":pctK(bf.n_3))+
      kv("body > 2\u00d7 "+f5+" flank",bf.dom_5==null?"\u2014":pctK(bf.dom_5))+
      kv("body > 2\u00d7 "+f3+" flank",bf.dom_3==null?"\u2014":pctK(bf.dom_3))+
      kv("body > 2\u00d7 both flanks",bf.dom_both==null?"\u2014":pctK(bf.dom_both))+
      (bf.hs!=null?kv("high-specificity set","yes \u2014 spec_ds "+bf.hs):"")+"</dl>"+
      how("How the 31-mer call is made","Detected = the region\u2019s weighted sum of unique 31-mer counts exceeds "+meta.det_wsum+
      " (counts below "+meta.min_abund+" ignored; weight \u221d segment length). Against Telescope this call is "+
      "99.8% specific (lines Telescope scores 0) and 98% sensitive (lines at \u2265 1 TPM). "+'Body vs flank compares length-normalised weighted sums (weight \u221d segment length), so a long body '+
      "is not favoured over a 1 kb flank by size."+(bf.oriented?"":" No locus strand: flanks are genomic left/right.")+
      " Segment positions are on the map (CCLE 31-mer lane).")+
      "</div>";
    if(bf.tis) kmChart='<div><div class="note" style="margin-top:2px">31-mer: share of each tissue\u2019s cell lines with the body '+
      "detected (weighted sum > "+meta.det_wsum+", as above)</div>"+tisChart(meta.tissues_kmer||meta.tissues,bf.tis,null,"body detected")+"</div>";
  } else km='<div><h3>31-mer (locus-unique k-mers)</h3><div class="note">no locus-unique 31-mer in the body: '+
    "k-mer evidence cannot be attributed to this locus (see mappability)</div></div>";
  return '<div class="panel"><h2>CCLE expression \u2014 '+NL.toLocaleString()+' cancer cell lines<span class="dlbtns">'+dlt("ccle","TSV","per-tissue counts for both readouts")+'</span></h2><div class="ccgrid">'+
    tel+km+(cc.tel||(bf&&bf.tis)?telChart+kmChart:"")+'</div><details class="how"><summary>About the two readouts</summary><div class="note">Two independent readouts of the same public CCLE RNA-seq runs: '+
    "Telescope reassigns multi-mapping reads by EM; the 31-mer readout asks whether k-mers unique to this locus occur in "+
    "each run. Where they disagree, the number of unique k-mers the locus has (mappability lanes, CCLE 31-mer lane) "+
    "is usually why."+(NK<NL?" The 31-mer readout uses "+NK.toLocaleString()+" of the "+NL.toLocaleString()+" runs: "+
      (NL-NK)+" runs whose k-mer records are ~25\u201330\u00d7 sparser than the rest (normal aligned coverage) are left out of it.":"")+
    "</div></details></div>";
}
/* FASTA of the locus body, fetched on click from the UCSC Genome Browser REST API.
   One request per click (guarded to at most one per second), strand-aware via
   revComp=1, coordinates passed as stored (0-based start, end-exclusive), which is
   the API's own convention. Nothing is prefetched. */
const UCSC_API="https://api.genome.ucsc.edu/getData/sequence";
const UCSC_DB={hg38:"hg38",t2t:"hs1"};
function fastaButtons(d,hg,t2){
  const b=(c,asm,lab)=>c?'<button class="ucsc fa" data-fa="'+asm+'" title="Fetches this locus\u2019s sequence from the '+
    'UCSC Genome Browser REST API (api.genome.ucsc.edu) when clicked; one request per click">FASTA '+lab+'</button>':"";
  return b(hg,"hg38","hg38")+b(t2,"t2t","T2T");
}
let _faLast=0;
async function fetchFasta(d,asm,note){
  const co=coordOf(d,asm); if(!co) return;
  const now=Date.now();
  if(now-_faLast<1000){ note.textContent="one request per second \u2014 try again in a moment"; return; }
  _faLast=now;
  const minus=co.strand==="-", unk=!(co.strand==="+"||co.strand==="-");
  const url=UCSC_API+"?genome="+UCSC_DB[asm]+";chrom="+encodeURIComponent(co.chrom)+
    ";start="+co.start+";end="+co.end+(minus?";revComp=1":"");
  note.textContent="fetching "+asm+" sequence from the UCSC Genome Browser REST API\u2026";
  let j;
  try{ const r=await fetch(url);
       if(!r.ok) throw new Error("HTTP "+r.status+(r.status===429?" (UCSC rate limit \u2014 wait and retry)":""));
       j=await r.json(); if(!j.dna) throw new Error(j.error||"no sequence in response"); }
  catch(e){ note.innerHTML="UCSC request failed: "+esc(e.message||String(e))+
    ' \u00b7 <a target="_blank" href="'+esc(url)+'">open the API URL</a>'; return; }
  const seq=j.dna.toUpperCase(), n=seq.length;
  if(n!==co.end-co.start){ note.textContent="UCSC returned "+n+" bp, expected "+(co.end-co.start)+" \u2014 not saved"; return; }
  const head=">"+d.versioned_id+" "+d.uid+" "+asm+" "+co.chrom+":"+(co.start+1)+"-"+co.end+
    "("+(unk?"+, locus strand unknown":co.strand)+") source=UCSC:"+UCSC_DB[asm];
  const fa=head+"\n"+seq.replace(/(.{60})/g,"$1\n").replace(/\n$/,"")+"\n";
  saveBlob(new Blob([fa],{type:"text/plain"}),d.combined_id+"_"+asm+".fa");
  note.innerHTML="saved "+esc(d.combined_id+"_"+asm+".fa")+" \u2014 "+n.toLocaleString()+" bp"+
    (minus?", reverse-complemented to the locus strand":"")+(unk?", + strand (locus strand unknown)":"")+
    ', from the <a target="_blank" href="https://genome.ucsc.edu/goldenPath/help/api.html">UCSC REST API</a>. '+
    "For many loci, use the bundle BEDs with the UCSC 2bit files instead.";
}
/* Data downloads. Each panel's values as a tab-separated table, written in the browser
   from the record already loaded: nothing is fetched. Lines starting with # name the locus,
   the table and its units; the first other line is the header. Shares are percentages of a
   group's samples; positions are 0-based start, end-exclusive (BED convention) and say so. */
const dlt=(kind,label,tip)=>'<button class="ucsc dlt" data-tsv="'+kind+'" title="download '+esc(tip)+' as a tab-separated file (written in your browser)">'+label+"</button>";
function tsvText(d,asm,kind){
  const LK=(typeof LOOKUP!=="undefined"&&LOOKUP)||{}, co=coordOf(d,asm)||{};
  const cell=v=>v==null?"":String(v).replace(/[\t\n\r]+/g," "), line=a=>a.map(cell).join("\t");
  const head=(what,notes)=>["# HERV catalog v2, dashboard v1.0 — "+d.versioned_id+" ("+d.uid+", "+d.combined_id+")","# table: "+what]
    .concat((notes||[]).map(n=>"# "+n));
  const pm=v=>v==null||v<0?"":(v/10).toFixed(1);                // per mille -> percent
  const out=[]; let name=kind;
  if(kind==="aliases"){
    out.push(...head("aliases"),line(["alias_type","alias","assignment","is_current"]));
    (d.aliases||[]).forEach(a=>out.push(line([a.alias_type,a.alias,a.assignment,a.is_current])));
  } else if(kind==="tissues"){
    const ts=d.ts, M=LK.tissue, G=M.groups, C=M.cx||{}, cx=ts.cx;
    const lxOff=!!(cx&&C.primary&&C.primary[cx[0]]==="intronic"&&C.host_orient[cx[1]]==="antisense");
    const co38=coordOf(d,"hg38"), hasCov=!!(d.cov&&d.cv&&d.pf&&co38);
    const TTL=(LK.top_samples||{}).labels||[], TT={}; (d.tt||[]).forEach(e=>{TT[e[0]]=e[1];});
    out.push(...head("primary tissues, one row per group (recount3 coverage, Snaptron junctions)",[
      "pct_* columns: percentage of the group's samples. detected = coverage per base > 1 over the locus's unique segments; body_dominant = detected and body mean coverage > 2x each unique flank; local_excess = detected and body coverage >= 2x exon-free sequence 2-10 kb either side"+(lxOff?" (not reported here: intronic element antisense to its host)":"")+"; own_sense_spliced = >= "+M.splice_min_reads+" own sense split reads (unique junctions).",
      "median_*_rpkm: median over the group's samples. exon_bins_mean_coverage / other_bins_mean_coverage: mean coverage per base per 1e9 aligned bases over the body's 100-bp bins that do / do not overlap a GENCODE v50 exon (all reads).",
      "highest_samples: up to three samples with mean coverage per unique body base per 1e9 aligned bases >= "+((LK.top_samples||{}).min||0.3)+", as sample=value.",
      "Detection is unstranded and counts host transcription; see the context note on the locus page before interpreting it."]),
      line(["group","kind","n_samples_coverage","n_samples_junctions","pct_detected","pct_body_dominant","pct_local_excess","pct_own_sense_spliced",
        "pct_spliced_incl_nonunique_junctions","pct_spliced_excl_possibly_shared","median_element_rpkm","median_host_rpkm","pct_host_expressed",
        "exon_bins_mean_coverage","other_bins_mean_coverage","highest_samples"]));
    G.forEach((g,i)=>{ const er=hasCov?covExonRest(d,co38,i):null, a=TT[i]||[], hs=[];
      for(let q=0;q<a.length;q+=2) hs.push(TTL[a[q]]+"="+(a[q+1]/1000));
      out.push(line([g[0],g[2],g[3],g[4]||"",pm(ts.d[i]),ts.b?pm(ts.b[i]):"",ts.lx&&!lxOff?pm(ts.lx[i]):"",pm(ts.s[i]),ts.sa?pm(ts.sa[i]):"",ts.sb?pm(ts.sb[i]):"",
        ts.em&&ts.em[i]!=null?(ts.em[i]/100):"",ts.hm&&ts.hm[i]!=null?(ts.hm[i]/100):"",ts.he?pm(ts.he[i]):"",
        er?+er[0].toFixed(4):"",er?+er[1].toFixed(4):"",hs.join(";")])); });
    if(ts.tv&&ts.tv.length){
      out.push("","# table: tumour vs matched adjacent normal (TCGA), mean paired log2 change in body coverage, unadjusted",
        "# call: q < 0.01 and >= 2-fold. evidence tier: A own sense splicing also rises; B excess over flanking exon-free sequence rises; C host gene or spanning junctions rise at least half as much; D none of these.",
        line(["project","n_pairs","log2_change","call","evidence_tier"]));
      ts.tv.forEach(t=>{ const p=M.projects[t[0]], tr=TS_TIER[t[3]];
        out.push(line([p[0],p[1],(t[1]/10).toFixed(1),t[2]===1?"higher in tumour":t[2]===-1?"lower in tumour":"no change called",tr?tr[0]:""])); });
    }
  } else if(kind==="ccle"){
    const cc=d.cc||{}, M=LK.ccle;
    out.push(...head("CCLE cell lines by tissue, two readouts of the same RNA-seq runs",[
      "telescope: lines at >= 1 TPM (RetroelementDB Telescope quantification, hg38); median and maximum TPM in the tissue.",
      "kmer_31: lines with the locus body detected (weighted sum of locus-unique 31-mer counts > "+M.det_wsum+")."]),
      line(["readout","tissue","n_lines","n_lines_meeting_criterion","median_tpm","max_tpm"]));
    if(cc.tel) M.tissues.forEach((T,i)=>out.push(line(["telescope",T[0],T[1],cc.tel.tis[i][2],cc.tel.tis[i][0],cc.tel.tis[i][1]])));
    if(cc.bf&&cc.bf.tis) (M.tissues_kmer||M.tissues).forEach((T,i)=>out.push(line(["kmer_31",T[0],T[1],cc.bf.tis[i],"",""])));
  } else if(kind==="rna"){
    const M=LK.rna_atlas, val={}; (d.ra||[]).forEach(v=>{val[v[0]]=v[1]/100;});
    out.push(...head("RNA Atlas Telescope TPM, one row per library (RetroelementDB; GSE138734)",["Values below "+M.min_tpm_stored+" TPM are not stored and are written as 0."]),
      line(["library","sample","sample_type","organ_system","library_type","tpm"]));
    M.libs.forEach((l,i)=>out.push(line([l[0],l[1],l[2],l[3],l[4]?"total RNA":"polyA",val[i]||0])));
  } else if(kind==="coverage"){
    const G=LK.tissue.groups, n=d.cv[1], b00=co.start+d.pf[0], UQ=covUniq(d,co);
    out.push(...head("recount3 coverage per 100-bp bin, hg38, one row per bin and one column per tissue group",[
      "Values: mean coverage per base per 1e9 aligned bases, mean over the group's samples (all reads), as stored (log-quantised in steps of about 6%; values under 0.01 are 0).",
      "unique_100mer_share: share of the bin covered by Umap k100 unique blocks. Under 0.5 the coverage depends on where the aligner placed reads shared with other copies (hatched on the map).",
      "start is 0-based, end is exclusive."]),
      line(["chrom","start","end","in_locus_body","unique_100mer_share"].concat(G.map(g=>g[0]))));
    for(let i=0;i<n;i++){ const a=b00+100*i;
      out.push(line([co.chrom,a,a+100,(a+100>co.start&&a<co.end)?1:0,UQ?UQ[i].toFixed(2):""].concat(G.map((_,g)=>+covAt(d,g,i).toFixed(3))))); }
  } else if(kind==="features"){
    name="map_features_"+asm;
    const PAD=1000, w0=Math.max(0,co.start-PAD), w1=co.end+PAD, isHg=asm==="hg38", inw=(a,b)=>b>w0&&a<w1, rows=[];
    const add=(lane,nm,a,b,strand,detail)=>rows.push([lane,nm,co.chrom,a,b,strand||"",detail||""]);
    add("locus",d.combined_id,co.start,co.end,co.strand,"locus extent");
    if(isHg) (d.segments||[]).filter(s=>inw(s.start,s.end)).forEach(s=>add("segments",s.repName,s.start,s.end,s.strand,s.segment_class));
    (d.repeats||[]).filter(r=>r.assembly===asm&&inw(r.start,r.end)).forEach(r=>add("RepeatMasker",r.rep_name,r.start,r.end,r.strand,[r.rep_class,r.rep_family].filter(Boolean).join("/")+"; "+r.pct_div+"% divergence"));
    for(const [rs,lab] of [["pm151","pm151 easy (151b)"],["umap100","Umap k100 unique"]])
      (((d.mappability||{}).blocks||{})[rs+"_"+asm]||[]).filter(b=>inw(b[0],b[1])).forEach(b=>add(lab,"mappable block",b[0],b[1],"",""));
    if(isHg){
      (d.geve||[]).filter(o=>inw(o.hg38_orf_start,o.hg38_orf_end)).forEach(o=>add("gEVE ORFs",o.geve_orf_id,o.hg38_orf_start,o.hg38_orf_end,o.orf_strand,"ORF class "+o.orf_class));
      (d.domains||[]).filter(o=>inw(o.hg38_start,o.hg38_end)).forEach(o=>add("HERVarium domains",o.gene||o.domain_desc,o.hg38_start,o.hg38_end,o.strand,[o.domain_desc,o.status,"score "+o.domain_score].filter(Boolean).join("; ")));
      (d.hervarium||[]).filter(e=>e.kind==="LTR"&&inw(e.start,e.end)).forEach(e=>{ add("HERVarium LTRs",e.id,e.start,e.end,e.strand,[e.role,"U3/R/U5 "+e.st].filter(Boolean).join("; "));
        [["U3",e.u3_start,e.u3_end],["R",e.r_start,e.r_end],["U5",e.u5_start,e.u5_end]].forEach(z=>{ if(z[1]!=null&&z[2]!=null) add("HERVarium LTRs",e.id+" "+z[0],z[1],z[2],e.strand,z[0]); }); });
    }
    if(typeof ALIASBAND!=="undefined"&&ALIASBAND) (d.aiv||[]).filter(r=>r[2]===asm&&!r[9]&&inw(r[3],r[4])).forEach(r=>
      add("alias band: "+(ABAND_LABEL[r[0]]||r[0]),r[1],r[3],r[4],r[5],(r[6]===1?"assigned to this locus":r[6]?"assigned to "+r[6]:"assigned to no locus")+
        "; overlap with locus segments "+r[8]+" bp"+(r[7]>1?"; "+r[7]+" parts merged to their extent":"")));
    const hp=isHg?"hg38_":"t2t_";
    (d.hvorf||[]).filter(o=>o[hp+"start"]!=null&&o[hp+"chrom"]===co.chrom&&inw(o[hp+"start"],o[hp+"end"])).forEach(o=>add("HERVOminer ORFs >= 81 aa",o.orf_id,o[hp+"start"],o[hp+"end"],o[hp+"strand"],
      o.aa_len+" aa; placed "+(o[hp+"placement"]==="exact"?"by exact sequence match":"on the most similar stretch")+(isHg&&o.geve_orf_id?"; identical to gEVE "+o.geve_orf_id:"")));
    gmGenes((d.gm||{})[asm]||[],w0,w1).forEach(g=>{ add("genes ("+(isHg?"GENCODE v50":"RefSeq hs1")+")",g.k,g.a,g.b,g.strand,g.n+" transcript"+(g.n>1?"s":"")+" in window; gene span");
      g.mg.forEach(e=>add("genes ("+(isHg?"GENCODE v50":"RefSeq hs1")+")",g.k+" exon",e[0],e[1],g.strand,"merged exon, clipped to transcripts in the window")); });
    const cc=d.cc||{}; if(cc.seg&&cc.asm===asm) cc.seg.filter(g=>inw(co.start+g[0],co.start+g[0]+g[1])).forEach(g=>add("CCLE 31-mer","locus-unique 31-mer segment",co.start+g[0],co.start+g[0]+g[1],"",g[2]+" CCLE lines detecting (k-mer count >= 2)"));
    if(isHg){ let src=null; if(d.arcs&&d.arcs.jx&&d.arcs.jx.length) src=d.arcs; else if(d.pjx&&d.pjx.w&&d.pjx.w.length&&typeof pjxDecode==="function") src=pjxDecode(d.pjx,co);
      if(src) src.jx.filter(j=>inw(j[0],j[1])).forEach(j=>add("junctions (Snaptron srav3h)","junction",j[0],j[1],j[3],Number(j[2]).toLocaleString("en-US").replace(/,/g,"")+" samples"+(src.packed?" (log-quantised, about +/-4%)":""))); }
    out.push(...head("features drawn on the locus map, "+asm+" "+co.chrom+":"+(w0+1)+"-"+w1+" (locus +/- 1 kb)",["start is 0-based, end is exclusive (BED convention). Features are those in the map window; junctions are the drawn subset."]),
      line(["lane","name","chrom","start","end","strand","detail"]));
    rows.forEach(r=>out.push(line(r)));
  } else return null;
  return {name:d.combined_id+"_"+name+".tsv",text:out.join("\n")+"\n"};
}
function downloadTSV(d,asm,kind){
  const t=tsvText(d,asm,kind); if(!t) return;
  saveBlob(new Blob([t.text],{type:"text/tab-separated-values"}),t.name);
}
/* Shared download helper (tests replace window.__saveBlob). */
function saveBlob(blob,name){
  if(typeof window!=="undefined"&&window.__saveBlob) return window.__saveBlob(blob,name);
  const a=document.createElement("a"); a.href=URL.createObjectURL(blob); a.download=name;
  document.body.appendChild(a); a.click(); setTimeout(()=>{URL.revokeObjectURL(a.href); a.remove();},1000);
}
/* Standalone copy of the locus map: CSS variables resolved to literal colours (a
   downloaded SVG has no stylesheet), hover data stripped, white background, a title
   line and the legend drawn inside the image. Built entirely in the browser. */
function exportSVG(d,asm){
  const svg=document.querySelector("#gfx svg"); if(!svg) return null;
  const cs=getComputedStyle(document.documentElement);
  const rv=s=>s.replace(/var\(--([a-z0-9-]+)\)/g,(m,k)=>cs.getPropertyValue("--"+k).trim()||"#000");
  const c=svg.cloneNode(true);
  c.querySelectorAll("[data-tip]").forEach(e=>e.removeAttribute("data-tip"));
  c.querySelectorAll("title").forEach(e=>e.remove());
  c.querySelectorAll(".hit").forEach(e=>e.remove());
  c.querySelectorAll("*").forEach(e=>{ for(const a of ["fill","stroke","style"]){
    const v=e.getAttribute(a); if(v&&v.includes("var(")) e.setAttribute(a,rv(v)); }
    // hover targets are fill="transparent", a CSS colour that SVG 1.1 editors (Inkscape) draw black
    for(const a of ["fill","stroke"]) if(e.getAttribute(a)==="transparent") e.setAttribute(a,"none"); });
  const vb=(svg.getAttribute("viewBox")||"0 0 1080 200").split(/\s+/).map(Number);
  const W=vb[2], top=26, used=(document.getElementById("gfx").dataset.used||"").split(",").filter(Boolean);
  const LEG={ltr:"ERV LTR",int:"ERV internal",orf:"gEVE ORF",dom:"HERVarium domain",u3:"U3",rr:"R",u5:"U5",
    hvo:"ORF \u2265 81 aa (solid = element sense; hollow = antisense)",hvn:"novel ORF \u2265 81 aa (HPRC, not in reference)",gene:"gene exon / intron",
    cage:"FANTOM5 CAGE peak",["rep-line"]:"LINE",["rep-sine"]:"SINE",["rep-dna"]:"DNA",["rep-other"]:"other TE",
    ["rep-low"]:"simple / low complexity",map1:"uniquely mappable",ccle:"CCLE 31-mer segment"};
  let lx=MAPL, ly=0, leg="";
  for(const k of Object.keys(LEG)){ if(!used.includes(k)) continue;
    const t=LEG[k], w=18+t.length*6.2;
    if(lx+w>W-10){ lx=MAPL; ly+=16; }
    leg+='<rect x="'+lx+'" y="'+(ly+2)+'" width="10" height="10" rx="2" fill="'+rv("var(--"+k+")")+'"/>'+
      '<text x="'+(lx+14)+'" y="'+(ly+11)+'" font-size="10" fill="#444">'+esc(t)+"</text>"; lx+=w+10; }
  if(used.includes("jx")){ ly+=16;
    leg+='<text x="'+MAPL+'" y="'+(ly+11)+'" font-size="10" fill="#444">junction samples</text>'+
      [[10,"10"],[1000,"1k"],[100000,"100k"]].map((p,i)=>'<line x1="'+(215+i*52)+'" y1="'+(ly+7)+'" x2="'+(235+i*52)+
      '" y2="'+(ly+7)+'" stroke="'+rv("var(--jx-within)")+'" stroke-width="'+jxW(p[0]).toFixed(2)+'" opacity="'+
      jxO(p[0]).toFixed(2)+'" stroke-linecap="round"/><text x="'+(239+i*52)+'" y="'+(ly+11)+'" font-size="9" fill="#666">'+
      p[1]+"</text>").join("")+'<text x="380" y="'+(ly+11)+'" font-size="10" fill="#444">above = sense, below = '+
      "antisense, dashed = no mappable anchor</text>"; }
  // coverage mode: heat-map colour key, the low-mappability hatch, and which groups the tracks show
  // (chosen on the page, so the file has to say)
  let defs="";
  if(used.includes("covheat")){ ly+=18;
    leg+='<text x="'+MAPL+'" y="'+(ly+11)+'" font-size="10" fill="#444">mean coverage per base per 10\u2079 aligned bases</text>'+
      [0.01,0.03,0.1,0.3,1,3,10,30].map((v,i)=>'<rect x="'+(MAPL+300+i*40)+'" y="'+(ly+2)+'" width="12" height="10" fill="'+covCol(v*1.05)+'"/>'+
        '<text x="'+(MAPL+315+i*40)+'" y="'+(ly+11)+'" font-size="9" fill="#666">'+(v<1?String(v).replace("0.","."):v)+"</text>").join(""); }
  if(used.includes("covhatch")){ ly+=16;
    leg+='<rect x="'+MAPL+'" y="'+(ly+2)+'" width="20" height="10" fill="#de4968"/><rect x="'+MAPL+'" y="'+(ly+2)+'" width="20" height="10" fill="url(#covhatchl)"/>'+
      '<text x="'+(MAPL+26)+'" y="'+(ly+11)+'" font-size="10" fill="#444">under half the bin has unique 100-mers (Umap): dips there follow the aligner, not expression</text>'; }
  const trk=asm==="hg38"&&COV.mode==="cov"&&d.cv&&d.cov&&(LOOKUP.tissue||{}).groups?covSel(d):[];
  if(trk.length){ const TG=LOOKUP.tissue.groups; ly+=18;
    let tx=MAPL+112; leg+='<text x="'+MAPL+'" y="'+(ly+11)+'" font-size="10" fill="#444">coverage tracks:</text>';
    trk.forEach((g,i)=>{ const t=TG[g][0]+" (n="+TG[g][3]+")", w=26+t.length*6.0;
      if(tx+w>W-10){ tx=MAPL+112; ly+=15; }
      leg+='<line x1="'+tx+'" y1="'+(ly+7)+'" x2="'+(tx+16)+'" y2="'+(ly+7)+'" stroke="'+COV_LINE[i%8]+'" stroke-width="2"/>'+
        '<text x="'+(tx+20)+'" y="'+(ly+11)+'" font-size="10" fill="#444">'+esc(t)+"</text>"; tx+=w+8; }); }
  const H=vb[3]+top+ly+28, co=coordOf(d,asm)||{};
  const title=d.combined_id+"  ("+d.uid+", "+d.versioned_id+")  \u00b7  "+asm+" "+co.chrom+":"+
    ((co.start||0)+1).toLocaleString()+"-"+(co.end||0).toLocaleString()+
    (co.strand==="+"||co.strand==="-"?"  ("+(co.strand==="-"?"\u2212":"+")+" strand"+(co.strand==="-"?"; drawn reversed, 5\u2032\u21923\u2032 left to right":"")+")":"");
  const inner=new XMLSerializer().serializeToString(c).replace(/^<svg[^>]*>/,"").replace(/<\/svg>\s*$/,"");
  // width/height in px with a matching viewBox; the sodipodi:namedview only sets the editor's opening
  // view (Inkscape otherwise opens at its own default zoom); browsers ignore it.
  return '<?xml version="1.0" encoding="UTF-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" '+
    'xmlns:sodipodi="http://sodipodi.sourceforge.net/DTD/sodipodi-0.dtd" xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" '+
    'width="'+W+'px" height="'+H+'px" viewBox="0 0 '+W+" "+H+'" font-family="Menlo,Consolas,monospace">'+
    '<sodipodi:namedview inkscape:zoom="1" inkscape:cx="'+(W/2)+'" inkscape:cy="'+(H/2)+'" inkscape:document-units="px" '+
    'pagecolor="#ffffff" inkscape:pageopacity="1"/>'+
    '<rect width="100%" height="100%" fill="#ffffff"/>'+
    '<text x="10" y="17" font-size="12" font-weight="bold" fill="#1b1b1f">'+esc(title)+"</text>"+
    '<g transform="translate(0,'+(top-vb[1])+')">'+inner+"</g>"+
    '<g transform="translate(0,'+(vb[3]+top+6)+')">'+leg+"</g>"+
    '<text x="'+(W-10)+'" y="'+(H-6)+'" font-size="9" fill="#888" text-anchor="end">HERV catalog v2 \u00b7 dashboard v1.0</text></svg>';
}
function downloadMap(d,asm,fmt){
  const s=exportSVG(d,asm); if(!s) return;
  const base=d.combined_id+"_"+asm+"_map";
  if(fmt==="svg"){ saveBlob(new Blob([s],{type:"image/svg+xml"}),base+".svg"); return; }
  const img=new Image(), url=URL.createObjectURL(new Blob([s],{type:"image/svg+xml"}));
  img.onload=()=>{ const k=2, cv=document.createElement("canvas");
    cv.width=img.width*k; cv.height=img.height*k;
    const g=cv.getContext("2d"); g.scale(k,k); g.drawImage(img,0,0); URL.revokeObjectURL(url);
    cv.toBlob(b=>saveBlob(b,base+".png"),"image/png"); };
  img.onerror=()=>{ URL.revokeObjectURL(url); alert("PNG export failed in this browser; use SVG."); };
  img.src=url;
}
/* One line naming the evidence this locus does not have, instead of a panel per
   absent layer. Each item says why it can be absent where that is structural. */
const LAYER_NAME={crossgenome:"hg38\u2013T2T alignment",dfam_aln:"Dfam alignment",dfam_hs1:"Dfam (hs1)",dfam_rm:"Dfam RepeatMasker",
  ervmap:"ERVmap",gene:"gene overlap",geve:"gEVE",hervarium:"HERVarium",hervd:"HERVd",repbase:"RepBase",retrotector:"RetroTector",
  tss:"TSS / FANTOM5",hervominer:"HERVOminer"};
function absentPanel(d,dfb){
  // "not screened" (the layer never looked at this locus) is kept apart from "none found"
  const ns=new Set(d.ns||[]), why=k=>ns.has(k)?"not screened":"none found";
  const miss=[];
  if(!dfb.consensus_name) miss.push(["Dfam alignment",ns.has("dfam_aln")?"not screened":"not screened against Dfam consensus"]);
  if(!d.geve.length) miss.push(["gEVE ORFs",why("geve")]);
  if(!d.domains.length) miss.push(["HERVarium domains",why("hervarium")]);
  if(!d.genes.length) miss.push(["overlapping genes",why("gene")]);
  if(!d.segments.length) miss.push(["hg38 segments","the locus has no hg38 coordinates"]);
  const nb=d.eb===2?'<div class="note" style="font-style:normal"><b>HERVarium-only locus</b> (entry batch 2): a HERVarium v5 element that '+
    "overlapped no earlier catalog locus (D41). Not screened by: "+[...ns].map(k=>LAYER_NAME[k]||k).join(", ")+
    "; nor by TU membership or the CCLE / TCGA / GTEx / ENCODE / Blueprint expression layers.</div>":"";
  if(!miss.length&&!nb) return "";
  return '<div class="panel"><h2>Not present for this locus</h2>'+nb+'<div class="absent">'+
    miss.map(m=>"<b>"+esc(m[0])+"</b>"+(m[1]?" ("+esc(m[1])+")":"")).join(" \u00b7 ")+"</div></div>";
}

// Snaptron splice-evidence summary. A strict ladder: the FIRST tier that
// applies is reported, so "donor or acceptor internal (sense)" implies no
// single sense junction had both ends inside, and an antisense tier implies no
// sense junction qualified at all.
//
// Two things this line deliberately does NOT do:
//  - it does not collapse "no evidence" into "not assessable". srav3h is
//    hg38-only and does not cover every alt contig, so ~4,000 loci cannot be
//    assessed at all; reporting those as negative would be a false statement.
//  - it does not derive the tier from the drawn arcs. Arcs are capped per
//    locus for bundle size, and the cap changes the tier on 405 loci, so the
//    line reports the full filtered evidence and says so when they can differ.
const SPLICE_TIER = {
  both_sense:  "donor and acceptor internal (sense)",
  one_sense:   "donor or acceptor internal (sense)",
  both_anti:   "donor and acceptor internal (antisense)",
  one_anti:    "donor or acceptor internal (antisense)",
  intronic:    "intronic \u2014 spanning junction"
};
const SPLICE_DETAIL = {
  donor:    "donor internal",
  acceptor: "acceptor internal",
  both:     "both, on separate splice junctions"
};
function spliceKv(d){
  const s=d.splice||{}, t=s.t;
  if(!t) return kv("splicing (Snaptron)",null);
  if(t==="not_assessable")
    return "<dt>splicing (Snaptron)</dt><dd><span class=\"note\">not assessable"+
           (s.d?" \u2014 "+esc(s.d):"")+"</span></dd>";
  if(t==="none")
    return "<dt>splicing (Snaptron)</dt><dd>no qualifying junction"+
           "<span class=\"note\"> (assessable; canonical, \u226510 samples)</span></dd>";
  let txt=SPLICE_TIER[t]||t;
  // The "specify which end" detail the ladder asks for, on the single-end tiers.
  if((t==="one_sense"||t==="one_anti") && s.d) txt+=" \u2014 "+(SPLICE_DETAIL[s.d]||s.d);
  // For the spanning tier the strand is what needs specifying, not the end.
  if(t==="intronic" && s.d) txt+=" ("+(s.d==="both"?"sense and antisense":esc(s.d))+")";
  return "<dt>splicing (Snaptron)</dt><dd>"+esc(txt)+
    (s.sc!=null?'<span class="note"> \u00b7 max '+(+s.sc).toLocaleString()+" samples</span>":"")+
    '<span class="note" title="Ladder: both-sense &gt; one-sense &gt; both-antisense &gt; '+
    'one-antisense &gt; intronic. Donor = the junction\u2019s 5\u2032 end. Computed from all '+
    'canonical junctions with \u226510 samples, not only the arcs drawn below \u2014 the '+
    'arc set is capped per locus.">\u00a0\u24d8</span></dd>';
}

function lineageKv(d,g){
  // This locus's own lineage(s), from the Navigator records overlapping it.
  const rows=(d.missillac||[]);
  const mine=[...new Set(rows.map(r=>r.lineage_id).filter(Boolean))];
  let out = mine.length
    ? "<dt>lineage (this locus)</dt><dd>"+mine.map(esc).join(", ")+
      (mine.length>1?'<span class="note"> \u00b7 '+mine.length+" Navigator records disagree</span>":"")+"</dd>"
    : kv("lineage (this locus)",null);
  if(g.dom_lineage){
    const pct=g.dom_frac==null?null:(100*g.dom_frac).toFixed(0);
    const weak=g.dom_frac!=null&&g.dom_frac<0.5;
    out += "<dt>group lineage</dt><dd>"+esc(g.dom_lineage)+
      '<span class="note'+(weak?" warn":"")+'"> \u00b7 '+
      (pct!=null?pct+"% of group loci":"dominant")+
      (g.n_lineages?", of "+g.n_lineages+" lineages in group":"")+"</span></dd>";
  }
  return out;
}
/* Column headers for the annotation tables: the catalog's column names in plain words.
   Positions in these tables are the stored values (0-based start, end-exclusive). */
const COL_LABEL={geve_orf_id:"gEVE ORF",orf_class:"ORF class",hg38_chrom:"chrom",hg38_orf_start:"start (hg38, 0-based)",hg38_orf_end:"end",
  orf_strand:"strand",domain_desc:"domain",domain_score:"score",hg38_start:"start (hg38, 0-based)",hg38_end:"end",genome:"assembly",
  ref_gene_name:"gene",ref_gene_id:"gene ID",gene_type:"gene type",overlap_type:"overlap",overlap_bp:"overlap (bp)",
  exon_overlap_bp:"exonic overlap (bp)",n_transcripts:"transcripts",seg_index:"segment",segment_class:"class",repName:"repeat name",
  repFamily:"repeat family",repClass:"repeat class",start:"start (0-based)",span:"length (bp)",rmsk_sw_score:"RepeatMasker SW score"};
const COL_WORDS=new Set(["gene_type","overlap_type"]);
function tbl(rows,cols){
  if(!rows||!rows.length)return '<div class="note">none</div>';
  const use=cols.filter(c=>rows.some(r=>r[c]!=null&&r[c]!==""));
  return "<table><tr>"+use.map(c=>"<th>"+esc(COL_LABEL[c]||c)+"</th>").join("")+"</tr>"+
    rows.map(r=>"<tr>"+use.map(c=>'<td class="'+(typeof r[c]==="number"?"mono":"")+'">'+fmt(COL_WORDS.has(c)?hum(r[c]):r[c])+"</td>").join("")+"</tr>").join("")+"</table>";
}
/* Subramanian 2011 HML-2 provirus detail. Only 87 of 39,733 loci carry this, so
   the panel is omitted entirely rather than rendered empty. Coordinates shown are
   the paper's own hg19 -- the hg38/T2T equivalents are already in the Coordinates
   panel, and repeating them here would imply the paper published them. */
/* ERV Navigator (Missillac) panel.

   Several rows on one locus is normal, not an error: our spans are internal-element
   extents, so one longer Navigator element can contain two of our loci and one of
   our loci can be hit by an element plus its flanking LTR records. The primary row
   is the best Jaccard; `margin` exposes how thin that call was, because a 0.001
   margin between two candidates is a coin-flip dressed as a decision.

   The lineage reconciliation is shown per row with its purity, and a name/coordinate
   DISAGREEMENT is called out explicitly. Navigator names its lineages after the LTR
   family; this catalog groups by internal element, so e.g. lineage ERVR-1.Theta.MER21
   sits on loci we group as MER4B and none of them carry a MER21* RepBase name. That
   is a real vocabulary difference, not a mapping error, and hiding it would let a
   user read "MER21" as our MER21. */
// ERV Navigator's own URL form: the identifier percent-encoded, parentheses included.
const navUrl=id=>"https://ervnavigator.fredhutch.org/locus/"+encodeURIComponent(id).replace(/\(/g,"%28").replace(/\)/g,"%29");
function missillacPanel(rows){
  if(!rows||!rows.length)return "";
  const pri=rows.find(r=>r.is_primary)||rows[0];
  const navlink=r=>{
    const u=r.url||navUrl(r.missillac_id);
    return '<a href="'+esc(u)+'" target="_blank" rel="noopener noreferrer">'+esc(r.missillac_id)+" \u2197</a>";
  };
  const disagree=pri.name_agrees_with_coords===0&&pri.name_match_level!=="numeric_expansion";
  const head='<dl class="kv">'+
    kv("category",pri.category)+
    kv("lineage",pri.lineage_id)+
    kv("clade",pri.clade)+
    kv("our group (by overlap)",pri.majority_group==null?null:
        pri.majority_group+" ("+(100*Number(pri.purity)).toFixed(0)+"% of "+
        (pri.confidence||"?")+"-confidence lineage hits)")+
    kv("lineage name matches",pri.name_match_group==null?"no name match":
        pri.name_match_group+" ("+(pri.name_match_level||"").replace(/_/g," ")+")")+
    kv("records on this locus",rows.length)+
    '</dl>';
  const warn=disagree
    ? '<div class="note" style="border-left:3px solid #a33;padding-left:8px">'+
      'Vocabulary conflict: the lineage name resolves to <b>'+esc(pri.name_match_group)+
      '</b> but the loci this lineage overlaps are grouped <b>'+esc(pri.majority_group)+
      '</b>. ERV Navigator names lineages after the LTR family; this catalog groups by '+
      'internal element. Treat the two names as different vocabularies, not synonyms.</div>'
    : "";
  const body=rows.map(r=>{
    const b=[];
    if(r.is_primary)b.push('<span class="badge">primary</span>');
    if(r.is_primary&&r.primary_margin!=null&&Number(r.primary_margin)<0.05)
      b.push('<span class="badge ambig" title="best and runner-up Jaccard differ by '+
        Number(r.primary_margin).toFixed(3)+' — a thin call">thin margin</span>');
    if(r.n_loci_for_record>1)b.push('<span class="badge ambig">'+r.n_loci_for_record+" loci</span>");
    if(r.strand_agree===0)b.push('<span class="badge collapse">strand differs</span>');
    if(r.lift_status&&r.lift_status!=="both")b.push('<span class="badge collapse">'+esc(r.lift_status)+"</span>");
    return "<tr><td>"+navlink(r)+"</td><td class=\"mono\">"+esc(r.rbrt_id||"")+"</td>"+
      "<td>"+esc(r.category||"")+"</td><td>"+esc(r.lineage_id||"")+"</td>"+
      '<td class="mono">'+(r.jaccard==null?"":Number(r.jaccard).toFixed(3))+"</td>"+
      '<td class="mono">'+(r.ovl_bp==null?"":Number(r.ovl_bp).toLocaleString())+"</td>"+
      "<td>"+b.join(" ")+"</td></tr>";
  }).join("");
  return '<div class="panel"><h2>ERV Navigator \u2014 '+rows.length+
    (rows.length===1?" record":" records")+"</h2>"+head+warn+
    "<table><tr><th>Missillac ID</th><th>RBRT</th><th>category</th><th>lineage</th>"+
    "<th>Jaccard</th><th>overlap bp</th><th></th></tr>"+body+"</table>"+
    '<div class="note">Jaccard and overlap are against this locus\u2019 hg38 span. '+
    'ERV Navigator coordinates were published on hg19 and lifted here.</div></div>';
}
function hml2Panel(rows){
  if(!rows||!rows.length)return "";
  return rows.map(r=>'<div class="panel"><h2>HML-2 provirus detail — '+
    esc(r.subramanian_id||"")+'</h2><dl class="kv">'+
    kv("estimated age (MYA)",r.estimated_age_mya)+
    kv("oldest common ancestor",r.oldest_common_ancestor)+
    kv("ORFs",r.orfs||"none reported")+
    kv("polymorphic",r.polymorphic)+
    kv("hg19 (as published)",r.chrom_hg19?r.chrom_hg19+":"+fmt(r.start_hg19)+"-"+fmt(r.end_hg19):null)+
    kv("strand",r.strand)+
    kv("mapping",r.map_status+(r.start_offset_bp!=null?" · start offset "+r.start_offset_bp+" bp":""))+
    kv("source table",r.source_table==="T1"?"Table 1 (fairly intact)":"Table 2 (partial internal)")+
    (r.is_tandem_partner?kv("note","one of a tandem pair sharing this locus"):"")+
    '</dl><div class="note">Subramanian et al. 2011, Retrovirology 8:90 — '+
    'coordinates lifted hg19→hg38 by two-way liftover consensus.</div></div>').join("");
}

function coordTable(d,xg){
  const rows=(d.coord||[]).map(c=>{
    const u=UCSC[c.assembly]; const pos=c.chrom+":"+(c.start+1)+"-"+c.end;
    return "<tr><td>"+esc(c.assembly)+'</td><td class=mono>'+
      (u?'<a target="_blank" href="'+u+pos+'">'+esc(pos)+"</a>":esc(pos))+
      "</td><td>"+esc(c.strand)+"</td><td class=mono>"+bp(c.span)+"</td><td>"+esc(c.contig_type||"—")+
      "</td><td>"+(c.coord_unreliable?"unreliable":"ok")+"</td><td>"+esc(c.lift_method||"—")+"</td></tr>";}).join("");
  return "<table><tr><th>assembly</th><th>position (1-based display)</th><th>strand</th><th>span</th>"+
    "<th>contig</th><th>flag</th><th>lift</th></tr>"+rows+"</table>"+
    (xg.pct_identity!=null?'<div class="note">cross-genome: '+Number(xg.pct_identity).toFixed(2)+
      "% identity, "+esc(xg.xg_class||"")+", edit distance "+fmt(xg.edit_dist)+"</div>":"")+
    '<div class="note">Stored coordinates are 0-based half-open (UCSC/BED). Displayed as 1-based inclusive.</div>';
}
// D57: ERVmap ids / names on a locus holding < 1/3 of the ERVmap element (and not its largest
// share) are listed but not matched by search or batch; compound ERVmap names are also split.
const ALIAS_NOTE={ervmap_id_partial:"partial overlap: this locus holds under a third of the ERVmap element; not used for search or batch matching",
  ervmap_alt_name_partial:"partial overlap: this locus holds under a third of the ERVmap element; not used for search or batch matching",
  ervmap_alt_name_part:"split: one name from a comma-joined ERVmap alt name"};
function aliasTable(al){
  const by={}; al.forEach(a=>{(by[a.alias_type]=by[a.alias_type]||[]).push(a);});
  return '<div class="acols">'+Object.keys(by).sort().map(t=>{
    const seen=new Set(),out=[];
    by[t].forEach(a=>{const k=a.alias+"|"+(a.assignment||"");if(seen.has(k))return;seen.add(k);
      out.push('<span class="mono">'+esc(a.alias)+"</span>"+
        (a.assignment?' <span class="badge">'+esc(a.assignment)+"</span>":"")+
        (a.is_current?"":' <span class="badge retired">retired</span>'));});
    return '<div class="ai"><span'+(ALIAS_NOTE[t]?' title="'+ALIAS_NOTE[t]+'"':"")+'>'+esc(t)+(ALIAS_NOTE[t]?' <span class="badge">'+ALIAS_NOTE[t].split(":")[0]+"</span>":"")+
      "</span><span>"+out.join("<br>")+"</span></div>";}).join("")+"</div>";
}

// ---- locus graphic ----
// Label gutter of the locus map, in SVG units. .covctl in index.html is indented by the same amount.
const MAPL=128;
/* Gene lane input: one entry per gene {k, n transcripts, a, b, strand, mg = merged
   exons in the window}. Layout 2 ships exactly that, packed by build_dashboard._gm_pack
   as [name, n, txStart, txEnd, strand, [flat exon intervals]]; layout 1 shipped every
   transcript, collapsed here by the same rule. */
function gmGenes(gm,w0,w1){
  if(gm.length&&Array.isArray(gm[0])) return gm.map(e=>{const mg=[];
    for(let i=0;i<e[5].length;i+=2) mg.push([e[5][i],e[5][i+1]]);
    return {k:e[0],n:e[1],a:e[2],b:e[3],strand:e[4],mg};});
  const byGene=new Map();
  gm.filter(t=>t.txEnd>w0&&t.txStart<w1).forEach(t=>{const k=t.name2||t.name;
    if(!byGene.has(k))byGene.set(k,{k,n:0,a:t.txStart,b:t.txEnd,strand:t.strand,ex:[]});
    const g=byGene.get(k); g.n++; g.a=Math.min(g.a,t.txStart); g.b=Math.max(g.b,t.txEnd);
    const es=t.exonStarts||[],ee=t.exonEnds||[];
    for(let i=0;i<es.length;i++) if(ee[i]>w0&&es[i]<w1) g.ex.push([+es[i],+ee[i]]);});
  return [...byGene.values()].map(g=>{
    g.ex.sort((p,q)=>p[0]-q[0]);
    const mg=[]; for(const e of g.ex){const l=mg[mg.length-1];
      if(l&&e[0]<=l[1])l[1]=Math.max(l[1],e[1]);else mg.push([e[0],e[1]]);}
    g.mg=mg; return g;});
}
async function drawLocus(d,co,asm){
  // called unawaited from render(); a throw here would otherwise be an invisible
  // rejected promise, leaving the "rendering…" placeholder on screen forever.
  try{ await drawLocus_(d,co,asm); }
  catch(e){ console.error("drawLocus",e);
    const g=$("gfx"); if(g) g.innerHTML='<div class="note" style="color:#a33">graphic failed: '+
      esc(e&&e.message||String(e))+'</div>'; }
}
// RepeatMasker lane colouring. Every class is drawn. ERV elements take the SAME two
// colours as the segment lane (LTR vs internal), so an element keeps its colour from
// lane to lane; other TE classes are pale context tints; low-information repeats
// (simple, low complexity, satellite, RNA, unknown) are grey, half height, unlabelled.
const REP_TE={LINE:"rep-line","LINE?":"rep-line",SINE:"rep-sine","SINE?":"rep-sine",
  DNA:"rep-dna","DNA?":"rep-dna",Retroposon:"rep-other",RC:"rep-other"};
const isInternalName=n=>/(-int|_I|-I|_int)$/i.test(n||"");
function repRole(r){
  if(r.rep_class==="LTR"||r.rep_class==="LTR?") return isInternalName(r.rep_name)?"int":"ltr";
  return REP_TE[r.rep_class]||"rep-low";
}
const STRONG=new Set(["ltr","int"]);

async function drawLocus_(d,co,asm){
  asm=asm||"hg38"; LASTDRAW=[d,co,asm];
  const isHg=asm==="hg38";
  // L is the lane-label gutter. At L=62 only ~9 monospace chars fit and 81% of
  // gene labels were clipped (e.g. "LOC124905662" rendered as "OC124905662").
  // L=128 holds ~19 at the 10.5 px label size; longer labels are ellipsised by laneLabel() with the full
  // string in a <title>, so nothing is silently truncated.
  const PAD=1000, W=1080, L=MAPL, R=14;
  const w0=Math.max(0,co.start-PAD), w1=co.end+PAD, span=w1-w0;
  const x=p=>L+(Math.min(Math.max(p,w0),w1)-w0)/span*(W-L-R);
  // Orientation (2026-10-09): a \u2212-strand locus is drawn mirrored so the element always reads
  // 5\u2032\u21923\u2032 left to right. Lanes are drawn in genomic order with x() and then mirrored as a
  // whole (MIR); text inside is counter-mirrored about its own x so it stays readable, and
  // start/end anchors swap so labels keep their side relative to the feature they name.
  const FLIP=co.strand==="-", XM=p=>FLIP?(L+W-R)-x(p):x(p);
  const MIR=svg=>!FLIP?svg:'<g transform="matrix(-1 0 0 1 '+(L+W-R)+' 0)">'+
    svg.replace(/<text\b([^>]*)>/g,(m,a)=>{
      if(/\btransform=/.test(a)) return m;
      const xm=a.match(/\bx="(-?[\d.]+)"/), X=xm?+xm[1]:0;
      // gutter labels (row names left of the data area) stay where they are, unmirrored,
      // and so do the coverage tracks' y-axis labels at the right edge (X = W-R-2, anchored end)
      if(X<L||X>=W-R-2) return '<text'+a+' transform="matrix(-1 0 0 1 '+(L+W-R)+' 0)">';
      a=a.replace(/text-anchor="(start|end)"/,(q,v)=>'text-anchor="'+(v==="start"?"end":"start")+'"');
      if(!/text-anchor=/.test(a)) a+=' text-anchor="end"';
      return '<text'+a+' transform="matrix(-1 0 0 1 '+(2*X)+' 0)">'; })+"</g>";
  // gEVE ORFs and HERVarium domains are stored in hg38 coordinates ONLY, so they
  // are omitted on t2t rather than drawn at wrong positions. Gene models are NOT:
  // the bundle is assembly-keyed, hg38 from GENCODE and t2t from hs1 RefSeq, each
  // in its own assembly's coordinates. Index by assembly, never assume hg38.
  const GA=((typeof LOOKUP!=="undefined"&&LOOKUP)||{}).gene_assemblies||[];
  const gmodels=gmGenes((d.gm||{})[asm]||[],w0,w1);
  const lanes=[], USED=new Set();
  /* Non-reference insertion loci (S35). The catalog coordinate is a short anchor marking an
     EMPTY site in the reference, so the ordinary segment lane would draw a few invisible bp.
     The element itself is drawn in its OWN panel above this map (insPanel) on its own axis:
     carrier offsets and reference coordinates cannot share a scale, and a lane sharing this
     axis read as if the element occupied reference bases. Here only the empty site is marked,
     and the anchor is greyed across the full lane stack (see `guides`) so the gap the element
     occupies in a carrier is visible against annotated reference flanks. */
  const pol=d.poly;
  if(pol&&pol.kind==="insertion"){
    const ins=pol.carrier_ins_bp||pol.ins_bp||0;
    lanes.push({label:"insertion point",sub:"reference \u2014 element absent",h:20,draw:()=>{
      const a=x(co.start), b=x(co.end), m=(a+b)/2;
      return '<path d="M'+(m-6)+' 13 L'+m+' 2 L'+(m+6)+' 13 Z" fill="var(--bad)">'+
             "<title>insertion point "+esc(co.chrom)+":"+ivx(co.start,co.end)+"</title></path>"+
             '<line x1="'+m+'" y1="13" x2="'+m+'" y2="19" stroke="var(--bad)" stroke-width="1.5"/>'+
             lbl(m+10,12,"\u25b2 "+bpx(ins)+" inserted here in "+pol.n+" of "+(pol.n_haplotypes||0)+
                 " haplotypes","var(--ink)",9,"start",true);}});
  }
  const reps=(d.repeats||[]).filter(r=>r.assembly===asm&&r.end>w0&&r.start<w1);
  // `segments` are the hg38 bases the locus owns (D48; Telescope features for Telescope loci,
  // RepeatMasker LTR-class elements otherwise). On t2t the LTR-class rows from
  // locus_repeat stand in, which is why the lane label names its source.
  const segs=isHg?(d.segments||[]).filter(s=>s.end>w0&&s.start<w1):[];
  // An insertion locus owns no reference segments: the anchor lane above already says so,
  // and an empty "locus extent" bar on a 6 bp anchor only adds noise.
  if(!(pol&&pol.kind==="insertion"))
  lanes.push({label:isHg?"segments":"locus extent",h:16,draw:()=>segs.length?segs.map(s=>{
      const c=s.segment_class==="ltr"?"var(--ltr)":"var(--int)"; USED.add(s.segment_class==="ltr"?"ltr":"int");
      const a=x(s.start),b=x(s.end),txt=(s.repName||"")+(s.segment_class==="ltr"?" (LTR)":"");
      const tp=card(s.repName||"segment",[["segment",(s.segment_class||"")+" #"+s.seg_index],
        ["family",[s.repFamily,s.repClass].filter(Boolean).join(" / ")],
        ["position",co.chrom+":"+ivx(s.start,s.end)+" ("+esc(s.strand||"")+")"],["length",bpx(s.end-s.start)],
        ["RepeatMasker SW score",s.rmsk_sw_score]],c);
      return rect(a,0,b-a,13,c,tp)+
        lbl((a+b)/2,9.7,txt,"var(--on-strong)",9,"middle",fits(b-a,txt,9));}).join("")
    :rect(x(co.start),0,x(co.end)-x(co.start),13,"var(--rep-low)",
       card("locus extent",[["position",co.chrom+":"+ivx(co.start,co.end)],["length",bpx(co.end-co.start)],
         ["note",isHg?"no segments stored for this locus":"segments are hg38-only"]]))+
     lbl((x(co.start)+x(co.end))/2,9.5,
         isHg?"locus extent (no segments stored)":"locus extent (t2t; segments are hg38-only)",
         "var(--on-rep)",9,"middle",true)});
  // Alias band (D68; toggle above the map). Each naming system's OWN interval for aliases that sit on
  // or touch this locus, drawn when it is not congruent with the locus extent (assigned here and both
  // ends within 10 bp). The m:n cases show here: one source interval spanning two loci, a neighbour's
  // alias overlapping this one, a source element offset from ours. Solid = assigned here; dashed =
  // assigned to another locus; grey = assigned to none. Overlapping intervals of a system stack.
  const AIV=(d.aiv||[]).filter(r=>r[2]===asm);
  if(ALIASBAND&&AIV.length){
    const bySys=new Map();
    for(const r of AIV){ if(!bySys.has(r[0])) bySys.set(r[0],[]); bySys.get(r[0]).push(r); }
    [...bySys.keys()].sort((p,q)=>abOrd(p)-abOrd(q)||p.localeCompare(q)).forEach(sys=>{
      const rows=bySys.get(sys), nc=rows.filter(r=>r[9]).length, drawn=rows.filter(r=>!r[9]&&r[4]>w0&&r[3]<w1);
      const ends=[], placed=drawn.slice().sort((p,q)=>p[3]-q[3]||q[4]-p[4]).map(r=>{
        const xa=x(r[3]); let k=ends.findIndex(v=>v<xa-1); if(k<0){ k=ends.length; ends.push(0); } ends[k]=x(r[4]); return [r,k]; });
      const NT=Math.min(ends.length,AB_MAXROW), over=placed.filter(p=>p[1]>=AB_MAXROW).length, lab=ABAND_LABEL[sys]||sys;
      const sub=[drawn.length?drawn.length+" not congruent":"",nc?nc+" congruent, not drawn":"",
                 over?"+"+over+" beyond "+AB_MAXROW+" rows":""].filter(Boolean).join(" \u00b7 ");
      lanes.push({label:"alias \u00b7 "+lab,sub,h:Math.max(NT*7+3,sub?26:12),draw:()=>{
        if(!drawn.length) return lbl((x(co.start)+x(co.end))/2,9,"every "+lab+" interval here matches the locus extent (\u00b110 bp)",
                                     "var(--mut)",8.5,"middle",true);
        return placed.filter(p=>p[1]<AB_MAXROW).map(([r,k])=>{
          const a=x(r[3]), b=x(r[4]), y0=k*7, w=Math.max(1.5,b-a), own=r[6]===1, oth=typeof r[6]==="string"&&r[6]?r[6]:"";
          const col=own?"var(--ab-own)":oth?"var(--ab-oth)":"var(--ab-none)"; USED.add(own?"ab-own":oth?"ab-oth":"ab-none");
          const len=r[4]-r[3], cid=oth&&typeof IDX!=="undefined"&&IDX&&IDX.uid2cid?(IDX.uid2cid[oth]||""):"";
          const tp=card(r[1],[["naming system",lab],["position",co.chrom+":"+ivx(r[3],r[4])+(r[5]?" ("+r[5]+")":"")],["length",bpx(len)],
            ["assigned to",own?"this locus":oth?(cid?cid+" ("+oth+")":oth):"no catalog locus (the interval only overlaps)"],
            ["overlap with this locus\u2019s segments",bpx(r[8])+" \u2014 "+(len?Math.round(100*r[8]/len):0)+"% of the interval"],
            ["parts",r[7]>1?r[7]+" intervals of this name, drawn as their extent":null],
            ["clipped",r[3]<w0||r[4]>w1?"extends beyond the map window":null],
            ["note",ABAND_NOTE[sys]||null],
            ["source","alias_interval \u2014 the system\u2019s own coordinates (lifted to "+asm+" where the source is on another assembly)"]],col);
          return own?rect(a,y0,w,5,col,tp)
            :'<rect x="'+a+'" y="'+(y0+0.5)+'" width="'+w+'" height="4" rx="1" fill="'+col+'" fill-opacity="0.18" stroke="'+col+
             '" stroke-width="0.9"'+(oth?' stroke-dasharray="3,1.5"':"")+tipA(tp)+'/>';
        }).join(""); }});
    });
  }
  // RepeatMasker lane: both assemblies. Labels are length-aware and separated, same
  // rule as the domain lane -- a 300 bp Alu is ~4 px wide at this scale.
  if(reps.length)lanes.push({label:"RepeatMasker",h:15,draw:()=>{
      let last=-1e9;
      return reps.slice().sort((p,q)=>p.start-q.start).map(r=>{
        const a=x(r.start),b=x(r.end),txt=r.rep_name||"", role=repRole(r), low=role==="rep-low"; USED.add(role);
        const ok=!low&&fits(b-a,txt,8)&&a-last>3; if(ok)last=b;
        const tp=card(txt||"repeat",[["class / family",[r.rep_class,r.rep_family].filter(Boolean).join(" / ")],
          ["position",co.chrom+":"+ivx(r.start,r.end)+" ("+(r.strand||"")+")"],["length",bpx(r.end-r.start)],
          ["divergence",r.pct_div==null?null:r.pct_div+"% from consensus"],
          ["shared by",r.n_loci>1?r.n_loci+" catalog loci":null]],"var(--"+role+")");
        return rect(a,low?3:0,Math.max(1.5,b-a),low?6:12,"var(--"+role+")",tp)+
               lbl((a+b)/2,9,txt,STRONG.has(role)?"var(--on-strong)":"var(--on-rep)",8,"middle",ok);
      }).join("");}});
  // Mappability lanes. Two resources on hg38 (pm151 Panmask "easy" at 151bp, and
  // Umap k100 single-read uniqueness); on t2t only Umap, because Panmask has no
  // T2T release -- the lane is omitted there rather than drawn empty, which would
  // read as "unmappable" when it means "no such resource".
  //
  // Blocks are shipped pre-clipped to locus +/-1000, the same window drawn here.
  // Both interval sets mark GOOD regions, so a GAP is the unmappable state; the
  // lane draws a faint full-width track under the blocks to make gaps legible as
  // absence rather than as background.
  const MAPRS=[["pm151","pm151 easy (151b)","var(--map1)"],
               ["umap100","Umap k100 unique","var(--map2)"]];
  const mp=d.mappability||{};
  MAPRS.forEach(([rs,lab,col])=>{
    const key=rs+"_"+asm, st=(mp.stats||{})[key], bl=(mp.blocks||{})[key];
    if(!st) return;                       // resource not present for this assembly
    if(st.no_data){
      lanes.push({label:lab,h:12,draw:()=>rect(x(w0),3,x(w1)-x(w0),7,"var(--maptrack)")+
        lbl((x(w0)+x(w1))/2,9,"no data \u2014 contig not covered by this resource",
            "var(--mut)",8.5,"middle",true)});
      return;
    }
    const segs2=(bl||[]).filter(b=>b[1]>w0&&b[0]<w1); USED.add("map1");
    const pct=st.frac==null?"":" \u2014 "+(100*st.frac).toFixed(0)+"% of locus";
    lanes.push({label:lab,h:12,draw:()=>{
      const tp=card(lab,[["mappable",st.frac==null?null:(100*st.frac).toFixed(0)+"% of locus"],
        ["longest unmappable run",st.longest_unmap==null?null:bpx(st.longest_unmap)],
        ["blocks overlapping locus",st.blocks],
        ["5\u2032 50 bp",st.t5==null?null:(st.t5?"mappable":"NOT mappable")],
        ["3\u2032 50 bp",st.t3==null?null:(st.t3?"mappable":"NOT mappable")],
        ["reading","filled = uniquely mappable; gaps are unmappable"]],col);
      let s='<g'+tipA(tp)+'>'+rect(x(w0),4,x(w1)-x(w0),5,"var(--maptrack)");   // gaps show through as this
      for(const b of segs2){
        const a=x(b[0]),e2=x(b[1]);
        s+=rect(a,3,Math.max(0.8,e2-a),7,col);
      }
      // element extent markers, so a reader can tell locus-internal gaps from
      // flanking ones without cross-referencing another lane
      s+=line(x(co.start),1,x(co.start),11,"var(--ink)",0.6)+
         line(x(co.end),1,x(co.end),11,"var(--ink)",0.6)+"</g>";
      return s;}});
  });
  // FANTOM5 per-locus CAGE peaks, drawn as ticks in the 5 px gap above the segment
  // lane (no lane of their own: fewer than 3% of loci carry one). Filled = same
  // strand as the locus, open = antisense.
  const f5m=((d.fantom5||{}).marks||{})[asm]||[];
  const f5in=f5m.filter(m=>m[0]>=w0&&m[0]<w1);
  if(f5in.length){
    USED.add("cage");
    const segLane=lanes[0], prev=segLane.draw;
    segLane.draw=()=>prev()+f5in.map(m=>{
      const X=x(m[0]), s=m[1]===1;
      const tp=card("FANTOM5 CAGE peak",[["position",co.chrom+":"+(m[0]+1).toLocaleString()],
        ["strand",s?"same as locus (sense)":"opposite to locus (antisense)"],
        ["max TPM",m[2]],["libraries \u2265 1 TPM",m[3]],
        ["peak set",m[4]?"FANTOM5 hg38-reprocessing (new peak)":"FANTOM5 hg19, lifted"]],"var(--cage)");
      return '<path d="M'+(X-3.5)+' -5 L'+(X+3.5)+' -5 L'+X+' 0 Z" fill="'+(s?"var(--cage)":"var(--pan)")+
        '" stroke="var(--cage)" stroke-width="1"'+tipA(tp)+'/>';}).join("");
  }
  // FANTOM5 CAGE lane REMOVED at v0.8. The layer's hit rate was too low to
  // justify the vertical space: it drew on a small minority of loci while
  // costing 22px of graphic height on every one. It was also never
  // independent evidence -- FANTOM CAT clusters derive from the same primary
  // CAGE data, so the two lanes agreeing was one observation, not two.
  // The builder retains _fantom5_payload and --f5-parquet, and locus_fantom5
  // is untouched in the catalog, so restoring this lane needs no recomputation.
  const orfs=isHg?(d.geve||[]).filter(o=>o.hg38_orf_end>w0&&o.hg38_orf_start<w1):[];
  if(orfs.length)USED.add("orf");
  if(orfs.length)lanes.push({label:"gEVE ORFs",h:15,draw:()=>orfs.map(o=>{
      const a=x(o.hg38_orf_start),b=x(o.hg38_orf_end),txt=o.orf_class||"ORF";
      const tp=card(o.geve_orf_id||txt,[["ORF class",o.orf_class],
        ["position",o.hg38_chrom+":"+ivx(o.hg38_orf_start,o.hg38_orf_end)+" ("+(o.orf_strand||"")+")"],
        ["length",bpx(o.hg38_orf_end-o.hg38_orf_start)+" \u00b7 "+Math.floor((o.hg38_orf_end-o.hg38_orf_start)/3)+" codons"],
        ...covOrfRows(d,co,o.hg38_orf_start,o.hg38_orf_end)],"var(--orf)");
      return arrow(a,b,12,"var(--orf)",o.orf_strand,tp)+
        lbl((a+b)/2,9.3,txt,"var(--on-strong)",9,"middle",fits(b-a,txt,9));}).join("")});
  const doms=isHg?(d.domains||[]).filter(o=>o.hg38_end>w0&&o.hg38_start<w1):[];
  if(doms.length)USED.add("dom");
  if(doms.length)lanes.push({label:"HERVarium domains",h:15,draw:()=>{
      // labels only where the box holds them AND no drawn label is within 3px
      let last=-1e9;
      return doms.slice().sort((p,q)=>p.hg38_start-q.hg38_start).map(o=>{
        const a=x(o.hg38_start),b=x(o.hg38_end),txt=o.gene||o.domain_desc||"";
        const ok=fits(b-a,txt,9)&&a-last>3; if(ok)last=b;
        const tp=card((o.gene||"domain")+(o.domain_desc?" \u2014 "+o.domain_desc:""),[["element",o.element],
          ["status",o.status],["score",o.domain_score],
          ["position","hg38:"+ivx(o.hg38_start,o.hg38_end)],["length",bpx(o.hg38_end-o.hg38_start)]],"var(--dom)");
        return rect(a,0,Math.max(2,b-a),12,"var(--dom)",tp)+lbl((a+b)/2,9.3,txt,"var(--on-strong)",9,"middle",ok);
      }).join("");}});
  // HERVarium LTRs with U3 / R / U5 (GRCh38 only). U3 is the transcript 5' part, so it sits on
  // the right on the minus strand; the segment coordinates are HERVarium's own.
  const hl=isHg?(d.hervarium||[]).filter(e=>e.kind==="LTR"&&e.end>w0&&e.start<w1):[];
  if(hl.length){ USED.add("u3"); USED.add("rr"); USED.add("u5");
    lanes.push({label:"HERVarium LTRs",h:15,draw:()=>hl.map(e=>{
      const segs=[["U3",e.u3_start,e.u3_end,"var(--u3)"],["R",e.r_start,e.r_end,"var(--rr)"],["U5",e.u5_start,e.u5_end,"var(--u5)"]]
        .filter(z=>z[1]!=null&&z[2]!=null);
      const L_=n=>n==null?null:bpx(n);
      const tp=card(e.id,[["role",e.role],["U3 / R / U5 call",e.st+(e.conf!=null?" (confidence "+Number(e.conf).toFixed(2)+")":"")],
        ["U3",e.u3_start!=null?L_(e.u3_end-e.u3_start):null],["R",e.r_start!=null?L_(e.r_end-e.r_start):null],["U5",e.u5_start!=null?L_(e.u5_end-e.u5_start):null],
        ["PBS",e.pbs_start!=null?"at "+(e.pbs_start+1).toLocaleString():null],["PPT",e.ppt_start!=null?"at "+(e.ppt_start+1).toLocaleString():null],
        ["subfamily",e.sub],["position",e.chrom+":"+ivx(e.start,e.end)+" ("+e.strand+")"],
        ["locus link",e.via==="linked_internal"?"via its linked internal element":null]],"var(--rr)");
      const a=x(Math.max(e.start,w0)),b=x(Math.min(e.end,w1));
      let g='<g'+tipA(tp)+'>'+rect(a,1,Math.max(1,b-a),10,"transparent")+
        '<rect x="'+a+'" y="1" width="'+Math.max(1,b-a)+'" height="10" fill="none" stroke="var(--rr)" stroke-width="0.8"'+
        (e.st==="LOW_CONF"?' stroke-dasharray="2,1.5"':"")+'/>';
      segs.forEach(z=>{const sa=x(Math.max(z[1],w0)),sb=x(Math.min(z[2],w1));
        if(sb>sa) g+='<rect x="'+sa+'" y="1" width="'+(sb-sa)+'" height="10" fill="'+z[3]+'"/>'+lbl((sa+sb)/2,9,z[0],z[0]==="R"?"var(--on-strong)":"#1b1b1f",8.5,"middle",fits(sb-sa,z[0],8.5));});
      [e.pbs_start,e.ppt_start].forEach((p_,i)=>{ if(p_!=null&&p_>=w0&&p_<=w1){const X=x(p_);
        g+='<path d="M'+(X-3)+' 13.5 L'+(X+3)+' 13.5 L'+X+' 10.5 Z" fill="#1b1b1f"><title>'+(i?"PPT":"PBS")+'</title></path>';}});
      return g+"</g>";}).join("")});
  }
  // HERVOminer ORFs >= 81 aa, one thin row per strand x frame. Solid = identical to a gEVE ORF.
  const hp=isHg?"hg38_":"t2t_";
  const hv=(d.hvorf||[]).filter(o=>o[hp+"start"]!=null&&o[hp+"chrom"]===co.chrom&&o[hp+"end"]>w0&&o[hp+"start"]<w1);
  if(hv.length){ USED.add("hvo");
    /* S46: ORFs that begin at the SAME 5' base are one feature to the reader -- the reference
       ORF and any longer allelic form of it start together and differ only in where they stop --
       so they share a single hovercard, and the length variation lives on that card rather than
       on a separate tooltip over the hatch. Key on the 5' base, which is start on + and end on -. */
    const key=o=>o[hp+"strand"]+":"+(o[hp+"strand"]==="+"?o[hp+"start"]:o[hp+"end"]);
    const grp=new Map();
    hv.forEach(o=>{const k=key(o); if(!grp.has(k)) grp.set(k,[]); grp.get(k).push(o);});
    const extOf=o=>{const xr=(d.hvext||[]).find(e=>e.orf_id===o.orf_id); if(!xr) return null;
      const ea=isHg?xr.ext_aa_hg38:xr.ext_aa;
      return (ea!=null&&ea>o.aa_len)?{xr:xr,ea:ea}:null;};
    /* One line per ORF: the reference length, then the SHORTEST and LONGEST forms that reach
       EXT_AF in 1KGP -- a common nonsense allele truncates it, a common stop-loss extends it. */
    const rowOf=o=>(d.hvext||[]).find(e=>e.orf_id===o.orf_id)||null;
    const says=o=>{const xr=rowOf(o), e=extOf(o), parts=[];
      if(xr&&xr.short_aa!=null&&xr.short_af>=EXT_AF)
        parts.push("shortest "+xr.short_aa+" aa on "+(100*xr.short_af).toFixed(1)+"% (nonsense)");
      if(e&&e.xr.af>=EXT_AF)
        parts.push("longest "+e.ea+" aa on "+(100*e.xr.af).toFixed(1)+"% ("+e.xr.ac+"/"+e.xr.an+", stop-loss)");
      if(parts.length) return o.aa_len+" aa in the reference \u00b7 "+parts.join(" \u00b7 ");
      if(e) return o.aa_len+" aa \u2192 "+e.ea+" aa on "+(100*e.xr.af).toFixed(1)+
        "% of alleles \u2014 below the "+(100*EXT_AF)+"% threshold";
      return o.aa_len+" aa \u00b7 no common length variant in 1KGP";};
    const cards={};
    for(const [k,L] of grp){
      L.sort((p,q)=>q.aa_len-p.aa_len);
      const o0=L[0], st=o0[hp+"strand"];
      const lo=Math.min(...L.map(o=>o[hp+"start"])), hi=Math.max(...L.map(o=>o[hp+"end"]));
      const multi=L.length>1;
      const rows=multi
        ? [["ORFs starting here",L.length+" \u2014 same 5\u2032 base, different stops"],
           ...L.map(o=>[o.orf_id,says(o)+(isHg&&o.geve_orf_id?" \u00b7 identical to gEVE "+o.geve_orf_id:"")])]
        : [["length",says(o0)]];
      rows.push(["position",co.chrom+":"+ivx(lo,hi)+" ("+st+")"]);
      if(!multi) rows.push(["placed",o0[hp+"placement"]==="exact"?"exact sequence match":
        "most similar stretch (identity "+Number(o0[hp+"identity"]).toFixed(3)+")"],
        ["gEVE",isHg?(o0.geve_orf_id||"no identical gEVE ORF"):null]);
      if(L.some(extOf)) rows.push(["length variation",
        "1KGP on CHM13: a stop-loss allele abolishes the stop, so the ORF reads to the next in-frame stop"+
        (isHg?"":" (extended length measured on this assembly)")]);
      rows.push(...(isHg?covOrfRows(d,co,lo,hi):[]));
      cards[k]=card(multi?L.length+" ORFs":o0.orf_id,rows,"var(--hvo)");
    }
    lanes.push({label:"ORFs \u2265 81 aa",sub:"HERVOminer",h:41,draw:()=>ORF_EXT_HATCH+hv.map(o=>{
      const s0=o[hp+"start"],s1=o[hp+"end"],st=o[hp+"strand"],fr=st==="+"?s0%3:s1%3,row=(st==="+"?0:3)+fr,y0=row*7;
      const a=x(Math.max(s0,w0)),b=x(Math.min(s1,w1));
      const tp=cards[key(o)];
      const sense=(co.strand||"+")===st;
      let g='<rect x="'+a+'" y="'+y0+'" width="'+Math.max(1,b-a)+'" height="5" fill="'+(sense?"var(--hvo)":"var(--pan)")+
        '" stroke="var(--hvo)" stroke-width="0.8"'+(o[hp+"placement"]==="similar"?' stroke-dasharray="2,1.2"':"")+tipA(tp)+'/>';
      /* Hatch the extra span when the extending allele is at or above EXT_AF. It carries the
         SAME card as the ORF it belongs to -- one feature, one hovercard. */
      /* A common nonsense allele truncates the ORF: mark where the premature stop falls. */
      const xrow=rowOf(o);
      if(xrow&&xrow.short_aa!=null&&xrow.short_af>=EXT_AF){
        const tp0=st==="+"?s0+xrow.short_aa*3:s1-xrow.short_aa*3;
        if(tp0>w0&&tp0<w1){ g+=line(x(tp0),y0-1,x(tp0),y0+6,"var(--bad)",1.4); USED.add("hvtrunc"); }
      }
      const e=extOf(o);
      if(e&&e.xr.af>=EXT_AF){
        {
          const ea=e.ea;
          const extbp=(ea-o.aa_len)*3, e0=st==="+"?s1:s0-extbp, e1=st==="+"?s1+extbp:s0;
          if(e1>w0&&e0<w1){
            const ea0=x(Math.max(e0,w0)),eb0=x(Math.min(e1,w1));
            g+='<rect x="'+ea0+'" y="'+y0+'" width="'+Math.max(1,eb0-ea0)+'" height="5" fill="url(#orfext)" '+
              'stroke="var(--hvo)" stroke-width="0.8" stroke-dasharray="1.5,1.5"'+tipA(tp)+'/>';
            USED.add("hvext");
          }
        }
      }
      return g;}).join("")});
  }
  /* S46b FALLBACK. HERVOminer covers only 3,115 loci (ERVmap-derived), so at 18,685 loci that do
     carry reference ORFs >= 81 aa the lane above is absent entirely -- HML2_1q22, with a 1,459 aa
     ORF, was one of them. Where there is no HERVOminer region we draw the six-frame scan of the
     same extent in the SAME lane, so the lane never reads as "no ORFs here" when there are ORFs.
     Shipped only for loci with no HERVOminer at all, so the two can never both appear. */
  const sc=(d.hvscan||[]).filter(o=>o.asm===asm&&o.chrom===co.chrom&&o.end>w0&&o.start<w1);
  if(!hv.length&&sc.length){ USED.add("hvo");
    const skey=o=>o.strand+":"+(o.strand==="+"?o.start:o.end);
    const sgrp=new Map();
    sc.forEach(o=>{const k=skey(o); if(!sgrp.has(k)) sgrp.set(k,[]); sgrp.get(k).push(o);});
    /* Same 1KGP stop-loss treatment as the HERVOminer half of the lane, so both say the same
       kinds of things. var_status distinguishes "assessed, no stop-loss allele" from the cases
       that could not be assessed at all -- an ORF running to the edge of the extent has no stop
       to lose, and one whose stop codon does not lift to CHM13 has no 1KGP evidence either way. */
    const SVAR={no_stop_in_extent:"runs to the edge of the locus extent \u2014 no stop codon to lose",
      not_assessed_no_lift:"not assessed \u2014 the stop codon does not lift to CHM13",
      not_assessed_codon_mismatch:"not assessed \u2014 the lifted CHM13 codon is not the same stop",
      no_stop_loss_allele:"no longer form seen in 1KGP"};
    const ssays=o=>{const parts=[];
      if(o.short_aa!=null&&o.short_af>=EXT_AF)
        parts.push("shortest "+o.short_aa+" aa on "+(100*o.short_af).toFixed(1)+"% (nonsense)");
      if(o.vs==="extended"&&o.ext_aa!=null&&o.af>=EXT_AF)
        parts.push("longest "+o.ext_aa+" aa on "+(100*o.af).toFixed(1)+"% ("+o.ac+"/"+o.an+", stop-loss)");
      if(parts.length) return o.aa_len+" aa in the reference \u00b7 "+parts.join(" \u00b7 ");
      if(o.vs==="extended"&&o.ext_aa!=null)
        return o.aa_len+" aa \u2192 "+o.ext_aa+" aa on "+(100*o.af).toFixed(1)+
          "% of alleles \u2014 below the "+(100*EXT_AF)+"% threshold";
      return o.aa_len+" aa \u00b7 "+(SVAR[o.vs]||"length variation not assessed");};
    const scards={};
    for(const [k,L] of sgrp){
      L.sort((p,q)=>q.aa_len-p.aa_len);
      const o0=L[0], lo=Math.min(...L.map(o=>o.start)), hi=Math.max(...L.map(o=>o.end)), multi=L.length>1;
      const rows=multi?[["ORFs starting here",L.length+" \u2014 same 5\u2032 base, different stops"],
                        ...L.map(o=>[o.sid,ssays(o)])]
                     :[["length",ssays(o0)]];
      rows.push(["position",co.chrom+":"+ivx(lo,hi)+" ("+o0.strand+")"],
        ["source","six-frame scan of this locus extent (stop-to-stop, \u2265 81 aa)"],
        ["HERVOminer","region not annotated"]);
      if(L.some(o=>o.vs==="extended")) rows.push(["length variation",
        "1KGP on CHM13: a stop-loss allele abolishes the stop, so the ORF reads to the next in-frame "+
        "stop (extended length measured on this assembly)"]);
      rows.push(...(isHg?covOrfRows(d,co,lo,hi):[]));
      scards[k]=card(multi?L.length+" ORFs":o0.sid,rows,"var(--hvo)");
    }
    lanes.push({label:"ORFs \u2265 81 aa",sub:"six-frame scan \u2014 no HERVOminer here",h:41,draw:()=>ORF_EXT_HATCH+sc.map(o=>{
      const fr=o.strand==="+"?o.start%3:o.end%3,row=(o.strand==="+"?0:3)+fr,y0=row*7;
      const a=x(Math.max(o.start,w0)),b=x(Math.min(o.end,w1)),tp=scards[skey(o)];
      const ssense=(co.strand||"+")===o.strand;
      let g='<rect x="'+a+'" y="'+y0+'" width="'+Math.max(1,b-a)+'" height="5" fill="'+(ssense?"var(--hvo)":"var(--pan)")+
        '" stroke="var(--hvo)" stroke-width="0.8" stroke-dasharray="3,1"'+tipA(tp)+'/>';
      if(o.short_aa!=null&&o.short_af>=EXT_AF){
        const tp0=o.strand==="+"?o.start+o.short_aa*3:o.end-o.short_aa*3;
        if(tp0>w0&&tp0<w1){ g+=line(x(tp0),y0-1,x(tp0),y0+6,"var(--bad)",1.4); USED.add("hvtrunc"); }
      }
      if(o.vs==="extended"&&o.af>=EXT_AF&&o.ext_aa>o.aa_len){
        const extbp=(o.ext_aa-o.aa_len)*3, e0=o.strand==="+"?o.end:o.start-extbp,
              e1=o.strand==="+"?o.end+extbp:o.start;
        if(e1>w0&&e0<w1){
          const ea0=x(Math.max(e0,w0)),eb0=x(Math.min(e1,w1));
          g+='<rect x="'+ea0+'" y="'+y0+'" width="'+Math.max(1,eb0-ea0)+'" height="5" fill="url(#orfext)" '+
            'stroke="var(--hvo)" stroke-width="0.8" stroke-dasharray="1.5,1.5"'+tipA(tp)+'/>';
          USED.add("hvext");
        }
      }
      return g;}).join("")});
  }
  /* S46 ORF pass 2: ORFs >= 81 aa seen in HPRC haplotype assemblies that overlap NO reference
     ORF at this locus and strand, i.e. absent from the reference annotation entirely. Same
     6-row strand x frame layout as the lane above, in a different hue to mark the source. */
  const nvAll=(d.hvnovel||[]).filter(o=>o.asm===asm&&o.chrom===co.chrom&&o.end>w0&&o.start<w1);
  if(nvAll.length){ USED.add("hvn");
    lanes.push({label:"Novel ORFs (HPRC)",sub:"\u2265 81 aa, not in reference",h:41,draw:()=>nvAll.map(o=>{
      const s0=o.start,s1=o.end,st=o.strand,fr=st==="+"?s0%3:s1%3,row=(st==="+"?0:3)+fr,y0=row*7;
      const a=x(Math.max(s0,w0)),b=x(Math.min(s1,w1)),pct=(100*o.frac).toFixed(1);
      const tp=card(o.nid,[["length",o.aa_len+" aa"],["position",co.chrom+":"+ivx(s0,s1)+" ("+st+")"],
        ["present in",o.nhp+" of "+o.nha+" haplotypes assessed ("+pct+"%)"],
        ["source","HPRC release 2 assemblies \u2014 six-frame scan of this locus extent"],
        ["why it is not in the reference","no reference ORF \u2265 81 aa overlaps this span on this strand; "+
          "the reference carries at least one stop codon here"]],"var(--hvn)");
      /* opacity carries frequency so a near-fixed novel ORF reads differently from a rare one */
      const op=(0.35+0.65*Math.min(1,o.frac/0.5)).toFixed(2);
      return '<rect x="'+a+'" y="'+y0+'" width="'+Math.max(1,b-a)+'" height="5" fill="var(--hvn)" fill-opacity="'+op+
        '" stroke="var(--hvn)" stroke-width="0.8"'+tipA(tp)+'/>';}).join("")});
  }
  // collapse isoforms to one lane per gene: union of exons, widest tx extent.
  // Drawing 6 lanes of the same gene wastes vertical space and hides whether any exon is in view.
  gmodels.slice().sort((p,q)=>p.a-q.a).forEach(g=>{
    const mg=g.mg;
    USED.add("gene");
    const gov=(d.genes||[]).find(h=>h.genome===asm&&(h.ref_gene_name===g.k||h.ref_gene_id===g.k))||{};
    const unnamed=/^ENSG\d+/.test(g.k);
    const GT={protein_coding:"coding",lncRNA:"lncRNA",processed_pseudogene:"pseudogene",
      unprocessed_pseudogene:"pseudogene",transcribed_unprocessed_pseudogene:"pseudogene"};
    const glab=unnamed?"unnamed "+(GT[gov.gene_type]||"gene"):g.k+(g.n>1?" ("+g.n+" tx)":"");
    lanes.push({label:glab,h:15,draw:()=>{
      const ov=(d.genes||[]).find(h=>h.genome===asm&&(h.ref_gene_name===g.k||h.ref_gene_id===g.k))||{};
      const tp=card(g.k,[["transcripts in window",g.n],["strand",g.strand],
        ["span",co.chrom+":"+ivx(g.a,g.b)],["exons in window",mg.length||"none (intronic)"],
        ["type",ov.gene_type],["overlap with locus",ov.overlap_bp==null?null:bpx(ov.overlap_bp)+
          (ov.exon_overlap_bp?" ("+bpx(ov.exon_overlap_bp)+" exonic)":"")],
        ["source",isHg?"GENCODE v50":"RefSeq (hs1)"]],"var(--gene)");
      let s='<g'+tipA(tp)+'>'+rect(x(g.a),0,Math.max(1,x(g.b)-x(g.a)),12,"transparent")+
        line(x(g.a),6,x(g.b),6,"var(--gene)",1);
      for(const [a,b] of mg) s+=rect(x(a),1.5,Math.max(1.5,x(b)-x(a)),9,"var(--gene)");
      s+="</g>"+lbl(x(Math.min(g.b,w1))+4,9.5,g.strand,"var(--mut)",10,"start",true);
      // y=9.5 put this ON the gene line at y=6, which struck through the text.
      // 13 clears the line and still sits inside the 15px lane.
      if(!mg.length) s+=lbl((x(Math.max(g.a,w0))+x(Math.min(g.b,w1)))/2,13,
          "intron only \u2014 no exon in window","var(--gene)",8.5,"middle",true);
      return s;}});});
  // Snaptron arc lane, hg38 only (srav3h has no t2t build). Unshifted so arcs sit
  // above the feature lanes they span, matching the TU view's layout.
  // Two possible sources, and only one is present per build (--debug-local decides).
  // `arcs` = full records with exact sample counts; `pjx` = the bit-packed
  // reference, which decodes to the same row shape. Debug is preferred when both
  // somehow appear (a stale mixed bundle) because its values are exact.
  //
  // NOTE the two do not select the same junctions: `arcs` takes a flat top-CAP by
  // support across the whole window, `pjx` takes top-15 with an end inside the
  // element plus the strongest spanning junction on each strand. The packed set is the
  // element-relevant one -- it keeps in-element junctions the flat cap drops -- so a
  // debug page and a public page legitimately show different arcs. The lane caption
  // states which rule produced what is on screen.
  let _arcsrc=null;
  if(isHg){
    if(d.arcs&&d.arcs.jx&&d.arcs.jx.length) _arcsrc=d.arcs;
    else if(d.pjx&&d.pjx.w&&d.pjx.w.length&&typeof pjxDecode==="function")
      _arcsrc=pjxDecode(d.pjx,co);
  }
  if(_arcsrc&&_arcsrc.jx.length&&typeof arcLane==="function"){
    const AH=46, inwin=_arcsrc.jx.filter(j=>j[1]>w0&&j[0]<w1);
    const nAnti=inwin.filter(j=>j.length>7?!!j[7]:(co.strand==="+"||co.strand==="-")&&j[3]!==co.strand).length;
    const HB=nAnti?30:0;
    USED.add("jx");
    lanes.unshift({label:"junctions",sub:nAnti?"sense \u2191  antisense \u2193":"",h:AH+HB,
      draw:()=>line(L,AH,W-R,AH,"var(--line)",0.8)+arcLane(_arcsrc,x,w0,w1,AH,co.strand,HB,(d.ts||{}).jb)+
      (typeof tssMarks==="function"?tssMarks((d.tx||{})[asm],co,x,co.strand):"")});
  }
  // CCLE 31-mer segments: each locus-unique segment, shaded by the share of the
  // 1,019 CCLE cell lines in which its k-mers are found (count >= 2)
  const _ccm=(LOOKUP||{}).ccle||{}, cc=d.cc||{}, NL=_ccm.n_lines_kmer||_ccm.n_lines||1019;
  if(cc.seg&&cc.seg.length&&cc.asm===asm){
    USED.add("ccle");
    const s0=co.start, span0=co.end-co.start;
    const side=r=>r<0?(co.strand==="-"?"3\u2032 flank":co.strand==="+"?"5\u2032 flank":"left flank"):
                   r>=span0?(co.strand==="-"?"5\u2032 flank":co.strand==="+"?"3\u2032 flank":"right flank"):"body";
    lanes.push({label:"CCLE 31-mer",h:12,draw:()=>rect(x(w0),5,x(w1)-x(w0),2,"var(--maptrack)")+
      cc.seg.filter(g=>s0+g[0]+g[1]>w0&&s0+g[0]<w1).map(g=>{
        const a=x(s0+g[0]), b=x(s0+g[0]+g[1]), f=g[2]/NL;
        const op=ccO(g[2],NL);
        const tp=card("locus-unique 31-mer segment",[["region",side(g[0])],
          ["position",co.chrom+":"+ivx(s0+g[0],s0+g[0]+g[1])],["length",bpx(g[1])],
          ["CCLE lines detecting",g[2].toLocaleString()+" of "+NL.toLocaleString()+" (k-mer count \u2265 2)"],
          ["max k-mer count",g[3]?Math.round(g[3]).toLocaleString():"0"]],"var(--ccle)");
        return '<g'+tipA(tp)+'>'+rect(a,1,Math.max(1.5,b-a),10,"#fff")+
          '<rect x="'+a+'" y="1" width="'+Math.max(1.5,b-a)+'" height="10" rx="1.5" fill="var(--ccle)" fill-opacity="'+
          op.toFixed(2)+'" stroke="var(--ccle)" stroke-width="0.6"/></g>';}).join("")});
  }
  // recount3 tissue breadth by region (5' background window | 5' flank | body | 3' flank |
  // 3' background window), one row per sample kind; darker = covered in more of that kind's
  // groups (tissue_map_layer.py, METHODS S22). Unique segments only, so stretches without a
  // unique segment have no measurement; per-base positions await the third cluster run.
  const _tm=((LOOKUP||{}).tissue||{}).map, _rg=(d.ts||{}).rg, _pm=(LOOKUP||{}).profile;
  if(isHg&&d.cov&&d.cv&&d.pf&&COV.mode==="cov"){ covLanes(d,co,lanes,USED,x,w0,w1,W,L,R); }
  else if(isHg&&_pm&&d.pf&&_tm){
    // 100-bp recount3 tissue profile (toolkit v3, tissue_profile_layer.py, D44): per bin, the
    // groups of each kind in which >= 10% of samples reach >= 0.1 per base per 1e9 aligned bases.
    // All reads, so bins in non-unique sequence (dashed) can carry multi-mapping reads.
    USED.add("cat1");
    const TG=(LOOKUP||{}).tissue.groups, pf=d.pf, n=pf[1], b00=co.start+pf[0];
    const unr=a_=>{const o=[];for(let j=0;j<a_.length;j+=2)for(let k=0;k<a_[j+1];k++)o.push(a_[j]);return o;};
    const TOPS=unr(pf[6]), MP=unr(pf[7]);
    const RL=["GTEx normal","TCGA normal","TCGA tumour","CCLE"];
    const KC=[0,1,2,3].map(k=>unr(pf[2+k]));
    _pm.kind_n.forEach((N,k)=>{
      if(!N) return;
      const col=k===3?"var(--ccle)":"var(--cat1)", C=KC[k];
      lanes.push({label:RL[k]+" (\u00a0"+N+")",h:10,draw:()=>{
        let g=rect(x(w0),4,x(w1)-x(w0),2,"var(--maptrack)"), i=0;
        while(i<n){
          let j=i; const nu=MP[i]<5;
          while(j+1<n&&C[j+1]===C[i]&&(MP[j+1]<5)===nu) j++;
          const a_=b00+100*i, e_=b00+100*(j+1);
          if(C[i]>0&&e_>w0&&a_<w1){
            let best=null; for(let t=i;t<=j;t++){const v=TOPS[t]; if(v!==-1&&(!best||v[1]>best[1])) best=v;}
            const mps=MP.slice(i,j+1), mpm=mps.reduce((p_,q_)=>p_+q_,0)/mps.length;
            const op=(0.15+0.85*C[i]/N)*(nu?0.5:1);
            const tp=card("recount3 coverage, "+RL[k]+" \u2014 100-bp bins",[["position",co.chrom+":"+ivx(a_,e_)+" ("+(j-i+1)+" bin"+(j>i?"s":"")+")"],
              ["groups covering it",C[i]+" of "+N+" "+RL[k]+" groups"],
              ["all kinds (first bin)",RL.map((l,q)=>l+" "+KC[q][i]+"/"+_pm.kind_n[q]).join(" \u00b7 ")],
              ["highest share (any kind)",best?TG[best[0]][1]+" "+(best[1]<10?"<1":Math.round(best[1]/10))+"%":"\u2014"],
              ["uniquely mappable (Umap k100)",Math.round(10*mpm)+"% of bases"+(nu?" \u2014 mostly not unique: may include multi-mapping reads":"")],
              ["rule","\u2265 "+Math.round(100*_pm.min_share)+"% of a group\u2019s samples at mean coverage \u2265 "+_pm.min_cov+" per base per 10\u2079 aligned bases (all reads)"]],col);
            const xa=x(Math.max(a_,w0)), xb=x(Math.min(e_,w1)), wd=Math.max(1,xb-xa);
            g+='<g'+tipA(tp)+'>'+rect(xa,0,wd,9,"#fff")+'<rect x="'+xa+'" y="0" width="'+wd+'" height="9" fill="'+col+'" fill-opacity="'+op.toFixed(2)+
              '"'+(nu?' stroke="'+col+'" stroke-width="0.6" stroke-dasharray="2,1.5"':'')+'/></g>';
          }
          i=j+1;
        }
        return g;}});
    });
  } else if(isHg&&_tm&&_rg){
    USED.add("cat1");
    const TG=(LOOKUP||{}).tissue.groups, s0=co.start;
    const PN={body:"body (unique segments)",up:"5\u2032 flank (unique segments)",dn:"3\u2032 flank (unique segments)",
      bg_up:"5\u2032 background window, 2\u201310 kb out",bg_dn:"3\u2032 background window, 2\u201310 kb out"};
    const RL=["GTEx normal","TCGA normal","TCGA tumour","CCLE"];
    _tm.kinds.forEach((kn,k)=>{
      const N=_tm.kind_n[k]; if(!N) return;
      const col=k===3?"var(--ccle)":"var(--cat1)";
      lanes.push({label:RL[k]+" ("+N+")",h:10,draw:()=>rect(x(w0),4,x(w1)-x(w0),2,"var(--maptrack)")+
        _tm.parts.filter(p=>_rg[p]).map(p=>{
          const r=_rg[p], R_=r[0], a=s0+R_[0], b=s0+R_[R_.length-1]; if(b<=w0||a>=w1) return "";
          const n=r[2+k], op=n?0.15+0.85*n/N:0;
          const top=r.slice(6).map(t=>TG[t[0]][1]+" "+(t[1]<10?"<1":Math.round(t[1]/10))+"%").join(", ");
          const tp=card(PN[p]+" \u2014 recount3 coverage",[["position",co.chrom+":"+ivx(a,b)],["unique bp measured",bpx(r[1])+" in "+(R_.length/2)+" stretch"+(R_.length>2?"es":"")],
            ["groups covering it",RL.map((l,i)=>l+" "+r[2+i]+"/"+_tm.kind_n[i]).join(" \u00b7 ")],
            ["highest shares",top||"none"],
            ["rule","\u2265 "+Math.round(100*_tm.min_share)+"% of a group\u2019s samples at mean coverage \u2265 "+_tm.min_cov+" per base per 10\u2079 aligned bases"]],col);
          let g='';
          for(let i=0;i<R_.length;i+=2){ const ra=s0+R_[i], rb=s0+R_[i+1]; if(rb<=w0||ra>=w1) continue;
            const xa=x(Math.max(ra,w0)), xb=x(Math.min(rb,w1)), wd=Math.max(1.5,xb-xa);
            g+=rect(xa,0,wd,9,"#fff")+'<rect x="'+xa+'" y="0" width="'+wd+'" height="9" rx="1" fill="'+col+'" fill-opacity="'+
              op.toFixed(2)+'" stroke="'+col+'" stroke-width="0.6"/>'; }
          return '<g'+tipA(tp)+'>'+g+'</g>';}).join("")});
    });
  }
  let y=0,body="";
  lanes.forEach(ln=>{
    body+='<g transform="translate(0,'+y+')">'+
      laneLabel(L-6,10,ln.label,"var(--mut)",10.5,L-6)+
      (ln.sub?lbl(L-6,23,ln.sub,"var(--mut)",9.5,"end",true):"")+MIR(ln.draw())+"</g>";
    y+=ln.h+5;});
  // locus extent guides + axis. For an insertion locus the "locus" is an empty anchor, so the
  // span between the guides is greyed across the whole lane stack: that band is the gap the
  // element occupies in a carrier and occupies in neither reference, and greying it is what
  // separates "nothing annotated here" from "nothing here". A 6 bp anchor is under 3 px at
  // this scale, so the band is widened to 7 px to stay visible between the flanking repeats.
  const _ins=pol&&pol.kind==="insertion";
  const guides=(_ins?(()=>{const a=Math.min(XM(co.start),XM(co.end)),b=Math.max(XM(co.start),XM(co.end)),
      w=Math.max(7,b-a), m=(a+b)/2;
    return '<rect x="'+(m-w/2)+'" y="0" width="'+w+'" height="'+y+'" fill="var(--rep-low)" '+
      'fill-opacity="0.38" stroke="var(--guide)" stroke-width="0.6"'+tipA(card("insertion site",
      [["position",co.chrom+":"+ivx(co.start,co.end)],["anchor",bpx(co.end-co.start)],
       ["element here","absent from "+asm],
       ["note","the element is drawn above, on its own axis"]]))+"/>";})():"")+
    line(XM(co.start),0,XM(co.start),y,"var(--guide)",1,"2,2")+
    line(XM(co.end),0,XM(co.end),y,"var(--guide)",1,"2,2");
  let axis=line(L,y+4,W-R,y+4,"var(--axis)",1);
  const ticks=5;
  // edge ticks anchor inward: a centred label at the last tick overflows the viewBox
  // and is clipped by the browser (the right-hand coordinate showed as "4,043,77").
  for(let i=0;i<=ticks;i++){const p=w0+(w1-w0)*i/ticks;
    const an=(i===0)!==FLIP?(i===0||i===ticks?"start":"middle"):(i===0||i===ticks?"end":"middle");
    axis+=line(XM(p),y+4,XM(p),y+8,"var(--axis)",1)+
      lbl(XM(p),y+20,Math.round(p).toLocaleString(),"var(--mut)",10,an,true);}
  axis+=lbl(L,y+35,asm+" "+co.chrom+"  ·  window "+(w1-w0).toLocaleString()+" bp  ·  locus "+
        (co.end-co.start).toLocaleString()+" bp"+(FLIP?"  ·  \u2190 coordinates decrease left to right (\u2212 strand, drawn 5\u2032\u21923\u2032)":
        co.strand==="+"?"  ·  + strand, drawn 5\u2032\u21923\u2032":""),"var(--mut)",10.5,"start",true);
  const LEG=[["ltr","ERV LTR"],["int","ERV internal"],["ab-own","alias interval assigned to this locus"],["ab-oth","alias interval assigned to another locus (dashed; m:n)"],["ab-none","alias interval assigned to no locus"],["orf","gEVE ORF"],["dom","HERVarium domain"],
    ["u3","U3"],["rr","R"],["u5","U5 (HERVarium; dashed outline = low-confidence call)"],
    ["hvo","ORF \u2265 81 aa \u2014 solid on the element\u2019s own strand, hollow antisense; dashed outline = six-frame scan (no HERVOminer region); hatched = allelic extension past the reference stop"],
    ["hvn","Novel ORF \u2265 81 aa seen in HPRC haplotypes, absent from the reference (shade = carrier frequency)"],
    ["gene","gene exon / intron"],["cage","FANTOM5 CAGE peak (open = antisense)"],["rep-line","LINE"],
    ["rep-sine","SINE"],["rep-dna","DNA"],["rep-other","other TE"],["rep-low","simple / low complexity"],
    ["map1","uniquely mappable"],["ccle","CCLE 31-mer segment (darker = detected in more cell lines)"],
    ["cat1","recount3 coverage breadth (darker = covered in more of that row\u2019s tissue / tumour groups; number in brackets = groups in the row)"]];
  $("gfx").dataset.used=[...USED].join(",");
  const legend='<div class="lg">'+LEG.filter(l=>USED.has(l[0])).map(l=>'<span><i style="background:var(--'+l[0]+')'+
    (l[0]==="rep-low"?";height:6px;vertical-align:1px":"")+'"></i>'+esc(l[1])+"</span>").join("")+
    (USED.has("ccle")?'<span class="jxkey">CCLE lines detecting <svg width="196" height="13">'+
      [[0,"0"],[1,"1"],[10,"10"],[100,"100"],[((LOOKUP||{}).ccle||{}).n_lines_kmer||1019,"all"]].map((p,i)=>'<rect x="'+(i*40+1)+'" y="1" width="14" height="11" rx="1.5" '+
        'fill="var(--ccle)" fill-opacity="'+ccO(p[0],((LOOKUP||{}).ccle||{}).n_lines_kmer||((LOOKUP||{}).ccle||{}).n_lines||1019).toFixed(2)+'" stroke="var(--ccle)" stroke-width="0.6"/>'+
        '<text x="'+(i*40+18)+'" y="11" font-size="10.5" fill="var(--mut)">'+p[1]+"</text>").join("")+"</svg></span>":"")+
    (USED.has("covheat")?'<span class="jxkey">mean coverage per base per 10\u2079 aligned bases '+covKey()+'</span>':"")+
    (USED.has("covhatch")?'<span class="jxkey"><svg width="22" height="12">'+COV_HATCH+'<rect x="1" y="1" width="20" height="10" fill="#de4968"/><rect x="1" y="1" width="20" height="10" fill="url(#covhatchl)"/></svg> '+
      'under half the bin has unique 100-mers (Umap): reads there are shared with other copies, so dips and spikes follow the aligner, not expression</span>':"")+
    (USED.has("jx")?'<span class="jxkey">junction samples <svg width="168" height="13">'+
      [[10,"10"],[1000,"1k"],[100000,"100k"]].map((p,i)=>'<line x1="'+(i*56+2)+'" y1="6" x2="'+(i*56+22)+
        '" y2="6" stroke="var(--jx-within)" stroke-width="'+jxW(p[0]).toFixed(2)+'" opacity="'+jxO(p[0]).toFixed(2)+
        '" stroke-linecap="round"/><text x="'+(i*56+26)+'" y="11" font-size="10.5" fill="var(--mut)">'+p[1]+"</text>").join("")+
      '</svg> \u00b7 above = sense, below = antisense \u00b7 dashed = no mappable anchor</span>':"")+
    '<span style="margin-left:auto">hover for details \u00b7 click to pin and copy</span></div>';
  const ORI=co.strand==="+"||co.strand==="-"?'<div class="orient'+(FLIP?" flip":"")+'"><b>'+(FLIP?"Reversed view":"Forward view")+
    '</b> \u2014 drawn along the HERV, 5\u2032 LTR \u2192 3\u2032 LTR left to right ('+(FLIP?"\u2212 strand: genomic coordinates decrease to the right, "+
    "and features on the + strand point left":"+ strand: genomic coordinates increase to the right")+
    "). Every locus is oriented this way, so elements of one group line up.</div>":
    '<div class="orient">Strand unknown \u2014 drawn in genomic orientation.</div>';
  $("gfx").innerHTML=ORI+abCtl(d,asm)+(isHg&&d.cov&&d.cv&&d.pf?covCtl(d):"")+'<svg viewBox="0 -6 '+W+" "+(y+50)+'" width="'+W+'">'+guides+body+axis+"</svg>"+legend+
    (gmodels.length?"":'<div class="note">no '+(isHg?"GENCODE":"RefSeq")+
      ' transcript in this window'+
      (GA.includes(asm)?"":" (no "+asm+" gene models in bundle)")+"</div>")+
    (d.segments.length?"":'<div class="note">No owned segments are drawn on this assembly\u2019s map; '+
      "the bar shows the locus extent.</div>")+
    // Legend for the arc lane. The classes and the quantisation are only meaningful
    // for the packed source, so the caption states which source drew the lane and
    // how many junctions were kept out of how many were considered.
    (_arcsrc&&_arcsrc.jx.length?'<div class="note">junctions: '+
      '<span style="color:var(--jx-edge)">━</span> one end in element  '+
      '<span style="color:var(--jx-within)">━</span> both ends in element  '+
      '<span style="color:var(--jx-span)">━</span> element within intron  '+
      '· above the line = sense, below = antisense · width = samples, same scale on every locus '+
      '· dashed = neither 50 bp anchor mappable'+
      (_arcsrc.packed
        ? " · Snaptron srav3h, strand-aware, canonical only; top 15 with an end in the element, plus the strongest "+
          "spanning junction on each strand; support and depth log-quantised (\u00b14%)"
        : " · Snaptron srav3h, top "+_arcsrc.shown+" of "+
          _arcsrc.n_total.toLocaleString()+" by sample count, exact values")+
      "</div>":"");
}
const tipA=t=>t?' data-tip="'+esc(t)+'"':"";
const rect=(x,y,w,h,f,tip)=>'<rect x="'+x+'" y="'+y+'" width="'+Math.max(1,w)+'" height="'+h+'" fill="'+f+'" rx="1.5"'+tipA(tip)+'/>';
/* hover-card body. rows: [[key,value],...]; values are escaped here. */
function card(title,rows,sw){
  const cp=v=>'<button class="tcp" data-copy="'+esc(v)+'" title="copy">copy</button>';
  return (sw?'<i style="background:'+sw+'"></i>':"")+'<b class="tt">'+esc(title)+"</b>"+cp(title)+
    rows.filter(r=>r&&r[1]!=null&&r[1]!=="").map(r=>{
      const v=String(r[1]), pos=/^(position|span)$/.test(r[0]);
      // copy the bare interval, without the "(+)" strand suffix
      return '<br><span class="k">'+esc(r[0])+":</span> "+esc(v)+(pos?cp(v.replace(/\s*\([+-]?\)\s*$/,"").replace(/\u2013/g,"-")):"");
    }).join("");
}
const bpx=n=>Number(n).toLocaleString()+" bp";
const ivx=(a,b)=>(a+1).toLocaleString()+"\u2013"+Number(b).toLocaleString();
const line=(x1,y1,x2,y2,c,w,dash)=>'<line x1="'+x1+'" y1="'+y1+'" x2="'+x2+'" y2="'+y2+
  '" stroke="'+c+'" stroke-width="'+w+'"'+(dash?' stroke-dasharray="'+dash+'"':"")+"/>";
// Lane label, right-anchored in the L-px gutter. Ellipsises rather than letting the
// browser clip at the viewBox edge, and keeps the full name in a <title> tooltip.
const laneLabel=(x,y,t,c,s,gutter)=>{
  const per=0.60*s, max=Math.max(3,Math.floor((gutter-4)/per)), full=String(t||"");
  const cut=full.length>max?full.slice(0,max-1)+"\u2026":full;
  return '<text x="'+x+'" y="'+y+'" fill="'+c+'" font-size="'+s+
    '" text-anchor="end" font-family="ui-monospace,Menlo,monospace">'+
    (cut===full?"":'<title>'+esc(full)+'</title>')+esc(cut)+"</text>";
};
const lbl=(x,y,t,c,s,a,show)=>show?'<text x="'+x+'" y="'+y+'" fill="'+c+'" font-size="'+s+
  '" text-anchor="'+a+'" font-family="ui-monospace,Menlo,monospace">'+esc(t)+"</text>":"";
// monospace at font-size s is ~0.60*s per char; require the box to hold the string with padding
const fits=(w,t,s)=>w>=(String(t||"").length*0.60*s)+6;
function arrow(x1,x2,h,f,strand,tip){
  const w=x2-x1,t=Math.min(7,Math.max(2,w*0.25));
  if(w<5)return rect(x1,0,w,h,f,tip);
  return strand==="-"
    ?'<path d="M'+(x1+t)+' 0 H'+x2+' V'+h+' H'+(x1+t)+' L'+x1+' '+h/2+' Z" fill="'+f+'"'+tipA(tip)+'/>'
    :'<path d="M'+x1+' 0 H'+(x2-t)+' L'+x2+' '+h/2+' L'+(x2-t)+' '+h+' H'+x1+' Z" fill="'+f+'"'+tipA(tip)+'/>';
}

function hervariumPanel(d){
  const E=d.hervarium||[]; if(!E.length) return "";
  const ni=E.filter(e=>e.kind==="internal").length, nl=E.length-ni;
  const rows=E.slice().sort((p,q)=>p.start-q.start).map(e=>({"HERVarium name":e.id,kind:e.kind,subfamily:e.sub,
    role:e.kind==="LTR"?e.role:(e.ltr5_id||e.ltr3_id?"LTRs: "+(e.ltr5_id?"5\u2032":"")+(e.ltr5_id&&e.ltr3_id?" + ":"")+(e.ltr3_id?"3\u2032":""):"no linked LTR"),
    "U3/R/U5":e.kind==="LTR"?e.st:"", domains:e.kind==="internal"?e.nd:"",
    position:e.chrom+":"+ivx(e.start,e.end)+" ("+e.strand+")"}));
  return '<div class="panel"><h2>HERVarium elements \u2014 '+ni+' internal, '+nl+' LTR</h2>'+
    '<div class="note" style="font-style:normal">HERVarium v5 names (searchable). Internal elements and their linked LTRs; '+
    'LTRs carry HERVarium\u2019s U3/R/U5 call (OK or LOW_CONF). GRCh38 only.</div>'+
    tbl(rows,["HERVarium name","kind","subfamily","role","U3/R/U5","domains","position"])+"</div>";
}
function hvorfPanel(d){
  const O=d.hvorf||[]; if(!O.length) return "";
  const g=O.filter(o=>o.geve_orf_id).length, sim=O.filter(o=>o.hg38_placement==="similar").length;
  const rows=O.slice().sort((p,q)=>q.aa_len-p.aa_len).map(o=>({ORF:o.orf_id,aa:o.aa_len,
    hg38:o.hg38_start!=null?o.hg38_chrom+":"+ivx(o.hg38_start,o.hg38_end)+" ("+o.hg38_strand+")"+(o.hg38_placement==="similar"?" ~":""):"not placed",
    hs1:o.t2t_start!=null?o.t2t_chrom+":"+ivx(o.t2t_start,o.t2t_end)+" ("+o.t2t_strand+")"+(o.t2t_placement==="similar"?" ~":""):"not placed",
    gEVE:o.geve_orf_id||""}));
  return '<div class="panel"><h2>HERVOminer ORFs \u2265 81 aa \u2014 '+O.length+'</h2>'+
    '<div class="note" style="font-style:normal">'+g+' identical to a gEVE ORF. Positions are re-derived from each protein sequence; '+
    '\u201c~\u201d = placed on the most similar stop-to-stop stretch ('+sim+' here). Shorter ORFs are in the catalog only.</div>'+
    tbl(rows,["ORF","aa","hg38","hs1","gEVE"])+"</div>";
}

// Expression of the GENCODE v50 genes at this locus (+/- 1 kb), recount3 coverage over each
// gene's exons (all reads), per tissue group (gene_expression_layer.py, D44).
function geneExprPanel(d){
  const gx=d.gx, m=(LOOKUP||{}).gene_expr, T=((LOOKUP||{}).tissue||{});
  if(!gx||!gx.length||!m||!T.groups) return "";
  const TG=T.groups, KN=(T.map||{}).kind_n||[55,24,46,2], RL=["GTEx","TCGA normal","TCGA tumour","CCLE"];
  const rows=gx.map(g=>{
    const rel=g[4]||"";
    const tag=(/own/.test(rel)?"element\u2019s own gene model":(/contains/.test(rel)?"host ("+rel.replace(/ ?contains| ?own/g,"")+")":rel))||"\u2014";
    return {gene:g[1], type:g[2], strand:g[3], relation:tag,
      "groups expressing (median \u2265 1)":RL.map((l,k)=>l+" "+g[5+k]+"/"+KN[k]).join(" \u00b7 "),
      "highest medians":(g[9]||[]).map(t=>TG[t[0]][1]+" "+(t[1]/10).toFixed(1)).join(", ")||"\u2014"};});
  return '<div class="panel"><h2>Expression of genes at this locus \u2014 '+gx.length+'</h2>'+
    '<div class="note" style="font-style:normal">recount3 coverage over each GENCODE v50 gene\u2019s exons (all reads, so HERV bases inside the gene count too), '+
    'as mean coverage per exon base per 10\u2079 aligned bases; median per group, release sample exclusions applied. Genes overlapping the locus \u00b1 1 kb.</div>'+
    tbl(rows,["gene","type","strand","relation","groups expressing (median \u2265 1)","highest medians"])+"</div>";
}

// RNA Atlas Telescope TPM (RetroelementDB; Russ & Iordanskiy 2025; RNA Atlas GSE138734), D45.
/* Cards DB-07 a, DB-08 a, DB-09 a (2026-12-01). RA_VIEW "strip" (default): summary with the reading line + one cell per
   sample, polyA row above total-RNA row, colour = TPM bin. "rows" ("by organ system" button): one row per organ system
   within a sample type; bars = share of samples >= 1 TPM in the polyA (solid) and total-RNA (outlined) library. The GTEx
   diamond of the earlier chart is dropped (DB-08 a): this panel shows RNA Atlas data only. Header counts come from
   lookup.rna_atlas.libs (298 samples, 591 libraries in build v2.14). */
let RA_VIEW="strip";
const RA_BINS=[[0.1,"< 0.1","#ffffff"],[1,"0.1\u20131","#DCEAF6"],[10,"1\u201310","#8DB9DE"],[100,"10\u2013100","#3A7FBF"],[Infinity,"\u2265 100","#0B3D73"]];
function raBin(v){ for(let k=0;k<RA_BINS.length;k++) if(v<RA_BINS[k][0]) return k; return RA_BINS.length-1; }
function rnaAtlasPanel(d){
  const m=(LOOKUP||{}).rna_atlas; if(!m) return "";
  if(RA_VIEW==="rows") return rnaAtlasPanelRows(d);
  const NS=new Set(m.libs.map(l=>l[2]+"|"+l[1])).size, NL=m.libs.length;
  const head='<div class="panel" id="rapanel"><h2>RNA Atlas \u2014 '+NS+" samples, "+NL+" libraries (polyA and total RNA)"+
    '<span class="dlbtns"><button class="ucsc raview" title="the earlier chart: share of samples at \u2265 1 TPM per organ system">by organ system</button>'+dlt("rna","TSV","TPM for every RNA Atlas library")+"</span></h2>"+
    '<div class="note" style="margin:-2px 0 6px">Telescope TPM from RetroelementDB (Russ &amp; Iordanskiy, <i>Mobile DNA</i> 2025) of the RNA Atlas (Lorenzi et al. 2021, GSE138734); Telescope loci only.</div>';
  const isTel=(d.aliases||[]).some(a=>a.alias_type==="telescope_id");
  if(!isTel) return head+'<div class="note">not a Telescope locus \u2014 the RNA Atlas quantification covers Telescope loci only.</div></div>';
  const L=m.libs, val={}; (d.ra||[]).forEach(v=>{val[v[0]]=v[1]/100;});
  // samples: name -> {type, system, v:[polyA, total]} (a sample has one library of each kind; 1 sample has polyA only)
  const S={}; L.forEach((l,i)=>{ const k=l[2]+"|"+l[1], o=(S[k]=S[k]||{n:l[1],t:l[2],s:l[3],v:[null,null]}); o.v[l[4]]=val[i]||0; });
  const all=Object.values(S), nA=all.filter(x=>x.v[0]!=null).length, nT=all.filter(x=>x.v[1]!=null).length;
  const dA=all.filter(x=>(x.v[0]||0)>=m.detect_tpm).length, dT=all.filter(x=>(x.v[1]||0)>=m.detect_tpm).length;
  const fmt1=v=>v==null?"\u2014":v>=100?Math.round(v).toLocaleString():v>=10?v.toFixed(0):v>=1?v.toFixed(1):v>0?v.toFixed(2):"0";
  // one-line reading of the polyA / total contrast
  const C=((LOOKUP||{}).tissue||{}).cx||{}, cx=(d.ts||{}).cx, intr=cx&&C.primary&&C.primary[cx[0]]==="intronic";
  let verdict;
  if(!dA&&!dT) verdict="Below "+m.detect_tpm+" TPM in every library.";
  else if(dA+dT<10) verdict="Sporadic: \u2265 "+m.detect_tpm+" TPM in only "+(dA+dT)+" librar"+(dA+dT===1?"y":"ies")+" \u2014 too few to read the polyA / total contrast.";
  else if(dT>=3*Math.max(dA,1)&&dT>=10) verdict="Seen mainly in <b>total RNA</b>, which keeps unspliced and intronic RNA: consistent with nuclear or pre-mRNA signal"+(intr?" \u2014 this locus is intronic, so most likely its host gene\u2019s pre-mRNA":"")+", not a processed transcript.";
  else if(dA>=3*Math.max(dT,1)&&dA>=10) verdict="Seen mainly in <b>polyA</b> libraries: a polyadenylated transcript.";
  else verdict="Seen in <b>both</b> library types: consistent with a processed (polyadenylated) transcript"+(intr?" or with host-gene signal (intronic locus)":"")+".";
  const top=all.filter(x=>Math.max(x.v[0]||0,x.v[1]||0)>=m.detect_tpm).sort((a,b)=>Math.max(b.v[0]||0,b.v[1]||0)-Math.max(a.v[0]||0,a.v[1]||0)).slice(0,4)
    .map(x=>esc(x.n)+' <span class="m">'+fmt1(x.v[0])+" / "+fmt1(x.v[1])+"</span>").join(", ");
  const sum='<div class="tssum"><div class="tshead"><b>\u2265 '+m.detect_tpm+' TPM in '+dA+" of "+nA+" polyA and "+dT+" of "+nT+" total-RNA libraries.</b></div>"+
    '<div class="tsl">'+verdict+"</div>"+(top?'<div class="tsl"><span class="m">highest (polyA / total TPM):</span> '+top+"</div>":"")+"</div>";
  // strip: one block per sample type; within a block samples ordered by organ system, then name
  const TY=[["tissue","Tissues"],["cancer cell line","Cancer cell lines"],["cell line","Other cell lines"],["cell type","Primary cell types"]];
  const CW=6, CH=11, LW=110; let y=0, out="", Wmax=0;
  for(const [ty,tl] of TY){
    const xs=all.filter(x=>x.t===ty).sort((a,b)=>a.s.localeCompare(b.s)||a.n.localeCompare(b.n)); if(!xs.length) continue;
    out+='<text x="0" y="'+(y+10)+'" font-size="11" font-weight="600" fill="var(--ink)">'+esc(tl)+' <tspan fill="var(--mut)" font-weight="400">('+xs.length+")</tspan></text>";
    y+=14; const RL=runLayout(xs.map(x=>x.s),LW,CW);
    ["polyA","total"].forEach((lab,k)=>{
      out+='<text x="'+(LW-6)+'" y="'+(y+9)+'" font-size="9.5" text-anchor="end" fill="var(--mut)">'+lab+"</text>";
      xs.forEach((x,j)=>{ const v=x.v[k], b=v==null?-1:raBin(v);
        out+='<rect x="'+RL.xs[j]+'" y="'+y+'" width="'+(CW-1)+'" height="'+CH+'" fill="'+(b<0?"none":RA_BINS[b][2])+'" stroke="'+(b<=0?"var(--line)":"none")+'" stroke-width="0.6"'+
          tipA(card(x.n,[["type / system",x.t+" \u00b7 "+x.s],["polyA TPM",fmt1(x.v[0])],["total-RNA TPM",fmt1(x.v[1])]],"var(--cat1)"))+"/>"; });
      y+=CH+1; });
    // organ-system sections under the block, every one labelled (staggered lines)
    const [lab,lh,lx]=runLabels(RL.runs,y,k=>[k,k.split(" ")[0]]); out+=lab;
    Wmax=Math.max(Wmax,RL.end,lx); y+=lh+10; }
  const key='<div class="note" style="font-style:normal;margin:2px 0 6px">TPM: '+RA_BINS.map(b=>'<span style="display:inline-block;width:12px;height:10px;background:'+b[2]+
    ';border:1px solid var(--line);vertical-align:-1px;margin:0 3px 0 8px"></span>'+b[1]).join("")+
    ' <span class="m">\u00b7 one cell per sample; hover for values; organ systems are labelled under each block</span></div>';
  return head+sum+key+'<svg class="rastrip" viewBox="0 0 '+Wmax+" "+y+'" width="100%" style="max-width:'+Wmax+'px">'+out+"</svg>"+
    how("Why polyA and total RNA differ","PolyA selection keeps processed, polyadenylated transcripts. Total-RNA libraries (rRNA-depleted) also keep unspliced, intronic and other non-polyadenylated RNA. An element seen in total RNA but not in polyA is usually carried by pre-mRNA or nuclear RNA \u2014 for an intronic locus, typically its host gene \u2014 rather than transcribed as its own processed RNA. Telescope reassigns multi-mapping reads by EM, so values at loci with little unique sequence depend on that reassignment (see the mappability lanes on the map).")+
    "</div>";
}
function rnaAtlasPanelRows(d){
  const m=(LOOKUP||{}).rna_atlas;
  if(!m) return "";
  const NS=new Set(m.libs.map(l=>l[2]+"|"+l[1])).size, NL=m.libs.length;
  const btns='<span class="dlbtns"><button class="ucsc raview on" title="back to the sample strip">by organ system</button>'+dlt("rna","TSV","TPM for every RNA Atlas library")+"</span>";
  const head='<div class="panel" id="rapanel"><h2>RNA Atlas \u2014 '+NS+" samples, "+NL+" libraries (polyA and total RNA)"+btns+"</h2>"+
    '<div class="note" style="margin:-2px 0 6px">RetroelementDB quantification (Russ &amp; Iordanskiy, <i>Mobile DNA</i> 2025) of the RNA Atlas (GSE138734)</div>';
  const isTel=(d.aliases||[]).some(a=>a.alias_type==="telescope_id");
  if(!isTel) return head+'<div class="note">not a Telescope locus \u2014 the RNA Atlas quantification covers Telescope loci only.</div></div>';
  const L=m.libs, val={}; (d.ra||[]).forEach(v=>{val[v[0]]=v[1]/100;});
  if(!d.ra||!d.ra.length) return head+'<div class="note">no library at \u2265 '+m.min_tpm_stored+' TPM.</div></div>';
  const TY=[["tissue","Tissues"],["cancer cell line","Cancer cell lines"],["cell line","Other cell lines"],["cell type","Primary cell types"]];
  const rows={};   // type|system -> {samples: {name: [polyA, total]}}
  L.forEach((l,i)=>{ const k=l[2]+"|"+l[3]; (rows[k]=rows[k]||{t:l[2],s:l[3],sm:{}});
    const o=(rows[k].sm[l[1]]=rows[k].sm[l[1]]||[null,null]); o[l[4]]=val[i]||0; });
  const fmt1=v=>v==null?"\u2014":v>=100?Math.round(v).toLocaleString():v>=10?v.toFixed(0):v>=1?v.toFixed(1):v>0?v.toFixed(2):"0";
  const RH=17, LW=172, BW=150, W_=LW+BW+96;
  const col=(types)=>{
    let y=0, out="";
    types.forEach(([ty,tl])=>{
      const rs=Object.values(rows).filter(r=>r.t===ty).sort((a,b)=>a.s.localeCompare(b.s)); if(!rs.length) return;
      out+='<text x="0" y="'+(y+12)+'" font-size="11.5" font-weight="600" fill="var(--ink)">'+esc(tl)+'</text>'; y+=18;
      rs.forEach(r=>{
        const sm=Object.entries(r.sm), N=sm.length;
        const na=sm.filter(([,v])=>v[0]!=null).length, nt=sm.filter(([,v])=>v[1]!=null).length;
        const pa=sm.filter(([,v])=>v[0]>=m.detect_tpm).length, pt=sm.filter(([,v])=>v[1]>=m.detect_tpm).length;
        const top=sm.filter(([,v])=>(v[0]||0)>0||(v[1]||0)>0).sort((a,b)=>Math.max(b[1][0]||0,b[1][1]||0)-Math.max(a[1][0]||0,a[1][1]||0)).slice(0,8)
          .map(([nm,v])=>nm+": "+fmt1(v[0])+" / "+fmt1(v[1]));
        const tp=card(r.s+" \u2014 "+tl.toLowerCase()+" ("+N+" sample"+(N>1?"s":"")+")",[
          ["\u2265 "+m.detect_tpm+" TPM, polyA",pa+" of "+na],["\u2265 "+m.detect_tpm+" TPM, total RNA",pt+" of "+nt],
          ["highest (polyA / total TPM)",top.join("; ")||"none \u2265 "+m.min_tpm_stored]],"var(--cat1)");
        out+='<g'+tipA(tp)+'><rect x="0" y="'+y+'" width="'+W_+'" height="'+RH+'" fill="transparent"/>'+
          '<text x="'+(LW-6)+'" y="'+(y+12)+'" font-size="10.5" text-anchor="end" fill="var(--mut)">'+esc(r.s)+' ('+N+')</text>'+
          '<rect x="'+LW+'" y="'+(y+3)+'" width="'+BW+'" height="11" fill="var(--maptrack)"/>'+
          (na?'<rect x="'+LW+'" y="'+(y+3)+'" width="'+(BW*pa/na).toFixed(1)+'" height="5" fill="var(--cat1)"/>':'')+
          (nt?'<rect x="'+LW+'" y="'+(y+9)+'" width="'+Math.max(0,BW*pt/nt-0.6).toFixed(1)+'" height="4.4" fill="#fff" stroke="var(--cat1)" stroke-width="0.9"/>':'')+
          '<text x="'+(LW+BW+6)+'" y="'+(y+12)+'" font-size="10" fill="var(--mut)">'+pa+'/'+na+' \u00b7 '+pt+'/'+nt+'</text></g>';
        y+=RH+1; });
      y+=6; });
    return '<svg class="rachart" viewBox="0 0 '+W_+' '+y+'" width="'+W_+'" height="'+y+'" font-family="inherit">'+out+'</svg>';
  };
  const key='<div class="note ikey" style="font-style:normal;margin:4px 0">'+
    '<svg width="22" height="10"><rect x="0" y="2" width="22" height="5" fill="var(--cat1)"/></svg> share of samples \u2265 '+m.detect_tpm+' TPM, polyA library \u00b7 '+
    '<svg width="22" height="10"><rect x="0.5" y="2" width="21" height="5" fill="#fff" stroke="var(--cat1)"/></svg> the same, total-RNA library \u00b7 '+
    'numbers: samples \u2265 '+m.detect_tpm+' TPM, polyA \u00b7 total. Total RNA keeps unspliced and intronic RNA, so intronic loci light up there far more than in polyA.</div>';
  return head+
    key+'<div style="display:flex;gap:18px;flex-wrap:wrap;align-items:flex-start">'+col(TY.slice(0,3))+col(TY.slice(3))+"</div></div>";
}

// ---- coverage view (S28, D46) ---------------------------------------------------------
// d.cov: uint8 codes, groups x bins (page group order), bins of 100 bp from co.start+pf[0];
// value = 0.01 (2^(c/12) - 1) mean coverage per base per 1e9 aligned bases (all reads).
let COV={mode:"det",sel:{}}, LASTDRAW=null;
// Alias band (D68): toggle above the locus map, remembered across loci (localStorage when available).
let ALIASBAND=(()=>{ try{ return localStorage.getItem("herv.aliasband")==="1"; }catch(e){ return false; } })();
const AB_MAXROW=6;
const ABAND_LABEL={telescope:"Telescope",ervmap:"ERVmap",hervarium:"HERVarium",geve:"gEVE ORF",ervnavigator:"ERV Navigator",
  hervd:"HERVd v3",hervd_atlas:"HervD Atlas",hervquant_id:"hervQuant",wang2014_hervh_id:"Wang 2014 HERVH",
  subramanian:"Subramanian 2011",kyriakou2025:"Kyriakou 2025",coffin2026:"Coffin 2026",
  grandi_hml6_name:"Grandi HML-6",grandi_hml10_name:"Grandi HML-10",grandi_hervw_name:"Grandi HERV-W"};
// Per-system caveats shown on every interval card of that system.
const ABAND_NOTE={coffin2026:"Coffin 2026 Source_Identifier spans are extraction windows that include host flank "+
  "(median \u2248525 bp past each end on GRCh38, \u2248240 bp on CHM13), so these bars are wider than the element by design"};
const AB_ORDER=Object.keys(ABAND_LABEL), abOrd=s=>{ const i=AB_ORDER.indexOf(s); return i<0?99:i; };
function aliasBandToggle(on){ ALIASBAND=!!on; try{ localStorage.setItem("herv.aliasband",on?"1":"0"); }catch(e){} covRedraw(); }
function abCtl(d,asm){
  const R=(d.aiv||[]).filter(r=>r[2]===asm); if(!R.length) return "";
  const nn=R.filter(r=>!r[9]).length, ns=new Set(R.map(r=>r[0])).size, nm=R.filter(r=>typeof r[6]==="string"&&r[6]).length;
  return '<div class="abctl note"><label title="draw each naming system\u2019s own interval for aliases that sit on or touch this locus '+
    'but do not match its extent (\u00b110 bp) \u2014 m:n and offset assignments"><input type="checkbox" class="abtog"'+(ALIASBAND?" checked":"")+
    ' onchange="aliasBandToggle(this.checked)"> alias band</label> \u2014 '+R.length+" alias interval"+(R.length===1?"":"s")+" from "+ns+
    " naming system"+(ns===1?"":"s")+"; "+nn+" not congruent with the locus extent"+(nm?", "+nm+" assigned to another locus":"")+"</div>";
}
const COV_KIND={"GTEx normal":0,"TCGA adjacent normal":1,"TCGA tumour":2,"TCGA metastatic":2,"cell line (CCLE)":3};
const COV_RAMP=["#fcfdbf","#fed395","#fea772","#f7705c","#de4968","#b73779","#8c2981","#641a80","#3b0f70","#140e36"];
const COV_LINE=["#D55E00","#0072B2","#009E73","#CC79A7","#E69F00","#56B4E9","#1b1b1f","#999999"];
const covV=c=>c?0.01*(Math.pow(2,c/12)-1):0;
const covF=v=>v==null?"\u2014":v>=100?Math.round(v).toLocaleString():v>=10?v.toFixed(0):v>=1?v.toFixed(1):v>=0.01?v.toFixed(2):"<0.01";
function covCol(v){ if(v<0.01) return null; const t=Math.min(0.999,(Math.log10(v)+2)/(Math.log10(50)+2)); return COV_RAMP[Math.floor(t*COV_RAMP.length)]; }
function covKey(){ return '<svg width="268" height="13">'+[0.01,0.03,0.1,0.3,1,3,10,30].map((v,i)=>'<rect x="'+(i*33+1)+'" y="1" width="12" height="11" fill="'+covCol(v*1.05)+'"/>'+
  '<text x="'+(i*33+15)+'" y="11" font-size="10.5" fill="var(--mut)">'+(v<1?String(v).replace("0.","."):v)+'</text>').join("")+"</svg>"; }
function covUnr(a){ const o=[]; for(let j=0;j<a.length;j+=2) for(let k=0;k<a[j+1];k++) o.push(a[j]); return o; }
const covAt=(d,g,i)=>covV(d.cov[g*d.cv[1]+i]);
function covMean(d,co,g,a,b){
  const b00=co.start+d.pf[0], n=d.cv[1]; let s=0,w=0;
  for(let i=Math.max(0,Math.floor((a-b00)/100)); i<n&&b00+100*i<b; i++){
    const lo=Math.max(a,b00+100*i), hi=Math.min(b,b00+100*i+100); if(hi>lo){ s+=covAt(d,g,i)*(hi-lo); w+=hi-lo; } }
  return w?s/w:null;
}
function covExonRest(d,co,g){
  const b00=co.start+d.pf[0], ex=covUnr(d.cv[2]); let se=0,ne=0,sr=0,nr=0;
  ex.forEach((f,i)=>{ const a=b00+100*i; if(a+100<=co.start||a>=co.end) return; const v=covAt(d,g,i); if(f){se+=v;ne++;} else {sr+=v;nr++;} });
  return (ne&&nr)?[se/ne,sr/nr]:null;
}
// share of each 100-bp bin covered by Umap k100 unique blocks (the map's mappability lane);
// null when the locus has no Umap data. Bins under 0.5 are hatched in the coverage view (D47).
function covUniq(d,co){
  const mp=(d.mappability||{}), bl=(mp.blocks||{}).umap100_hg38, stt=((mp.stats||{}).umap100_hg38)||{};
  if(!bl||stt.no_data) return null;
  const b00=co.start+d.pf[0], n=d.cv[1], out=new Float32Array(n);
  for(const [a,b] of bl){ for(let i=Math.max(0,Math.floor((a-b00)/100)); i<n&&b00+100*i<b; i++){
    const lo=Math.max(a,b00+100*i), hi=Math.min(b,b00+100*i+100); if(hi>lo) out[i]+=(hi-lo)/100; } }
  return out;
}
// Two hatches (2026-10-09): over the heat map only thin lines, no wash, so the cell colours keep
// their value; over the coverage tracks the white wash stays (it does not change a line's value).
/* S46: hatch for the stop-loss extension drawn past a HERVOminer ORF's reference stop, and the
   allele-frequency floor above which it is drawn at all (the user's 5% threshold). */
const EXT_AF=0.05;
const ORF_EXT_HATCH='<defs><pattern id="orfext" width="4" height="4" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">'+
  '<rect width="4" height="4" fill="#ffffff"/><line x1="0" y1="0" x2="0" y2="4" stroke="var(--hvo)" stroke-width="1.4"/></pattern></defs>';
const COV_HATCH='<defs><pattern id="covhatch" width="4" height="4" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">'+
  '<rect width="4" height="4" fill="#ffffff" fill-opacity="0.35"/><line x1="0" y1="0" x2="0" y2="4" stroke="#3a3a3a" stroke-width="1.1" stroke-opacity="0.55"/></pattern>'+
  '<pattern id="covhatchl" width="5" height="5" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">'+
  '<line x1="0" y1="0" x2="0" y2="5" stroke="#3a3a3a" stroke-width="0.7" stroke-opacity="0.5"/></pattern></defs>';
function covSel(d){ return COV.sel[d.uid]||(COV.sel[d.uid]=d.cv[3].slice()); }
function covRedraw(){ if(LASTDRAW) drawLocus(...LASTDRAW); }
function covMode(m){ COV.mode=m; covRedraw(); }
function covAdd(g){ g=+g; if(!LASTDRAW||isNaN(g)) return; const s=covSel(LASTDRAW[0]); if(!s.includes(g)&&s.length<8) s.push(g); covRedraw(); }
function covDel(g){ if(!LASTDRAW) return; const s=covSel(LASTDRAW[0]); const i=s.indexOf(+g); if(i>=0) s.splice(i,1); covRedraw(); }
if(typeof window!=="undefined"){ window.covMode=covMode; window.covAdd=covAdd; window.covDel=covDel; }
function covCtl(d){
  const TG=(LOOKUP.tissue||{}).groups||[], on=COV.mode==="cov", sel=covSel(d);
  const b=(m,t)=>'<button class="covbtn'+(COV.mode===m?' on':'')+'" onclick="covMode(\''+m+'\')">'+t+'</button>';
  let h='<div class="covctl"><span class="k" title="What the tissue lanes at the bottom of the map show. detection: how many tissue groups cover each 100-bp bin. coverage: mean read depth per bin for all '+TG.length+' groups, with selectable line tracks.">tissue lanes on the map show:</span>'+b("det","detection")+b("cov","coverage");
  if(on){
    h+='<span class="k" style="margin-left:14px">tracks:</span>'+sel.map((g,i)=>'<span class="covchip"><i style="background:'+COV_LINE[i%8]+'"></i>'+
      esc(TG[g][1])+' <a href="javascript:void(0)" onclick="covDel('+g+')" title="remove">\u00d7</a></span>').join("")+
      (sel.length<8?'<select onchange="covAdd(this.value)"><option value="">+ add group\u2026</option>'+
        TG.map((g,i)=>sel.includes(i)?"":'<option value="'+i+'">'+esc(g[1])+' ('+g[3]+')</option>').join("")+'</select>':"");
  }
  return h+"</div>";
}
function covOrfRows(d,co,a,b){
  if(!d.cov||!d.cv||!d.pf) return [];
  const TG=(LOOKUP.tissue||{}).groups||[], sel=covSel(d).slice(0,4);
  const v=sel.map(g=>[g,covMean(d,co,g,a,b),covMean(d,co,g,co.start,co.end)]);
  return [["mean coverage over ORF (locus body)",v.map(t=>TG[t[0]][1]+" "+covF(t[1])+" ("+covF(t[2])+")").join(" \u00b7 ")]];
}
function covLanes(d,co,lanes,USED,x,w0,w1,W,L,R){
  const TG=(LOOKUP.tissue||{}).groups||[], n=d.cv[1], b00=co.start+d.pf[0], G=TG.length;
  const bm=TG.map((_,g)=>covMean(d,co,g,co.start,co.end)||0);
  const kinds=[[0,"GTEx"],[1,"TCGA normal"],[2,"TCGA tumour"],[3,"CCLE"]];
  const rows=[]; kinds.forEach(([k])=>{ TG.map((g,i)=>i).filter(i=>(COV_KIND[TG[i][2]]??2)===k).sort((p,q)=>bm[q]-bm[p]).forEach(i=>rows.push([i,k])); });
  const RH=1.8, GAP=4, KY={}; let yy=0, pk=-1;
  rows.forEach(r=>{ if(r[1]!==pk){ if(pk>=0) yy+=GAP; KY[r[1]]=[yy]; pk=r[1]; } r.push(yy); yy+=RH; KY[r[1]][1]=yy; });
  USED.add("covheat");
  const i0=Math.max(0,Math.floor((w0-b00)/100)), i1=Math.min(n,Math.ceil((w1-b00)/100));
  const UQ=covUniq(d,co), lowU=i=>UQ!=null&&UQ[i]<0.5;
  let nLow=0, nBody=0; for(let i=0;i<n;i++){ const a=b00+100*i; if(a+100>co.start&&a<co.end){ nBody++; if(lowU(i)) nLow++; } }
  if(nLow) USED.add("covhatch");
  const hatchRuns=(y0,h)=>{ let o="", i=i0; while(i<i1){ if(!lowU(i)){ i++; continue; } let j=i; while(j+1<i1&&lowU(j+1)) j++;
      const xa=x(Math.max(b00+100*i,w0)), xb=x(Math.min(b00+100*(j+1),w1)); o+='<rect x="'+xa.toFixed(1)+'" y="'+y0.toFixed(1)+'" width="'+Math.max(0.6,xb-xa).toFixed(1)+'" height="'+h.toFixed(1)+'" fill="url(#covhatchl)" pointer-events="none"/>'; i=j+1; }
    return o; };
  lanes.push({label:"coverage \u00b7 "+G+" groups",h:Math.ceil(yy)+2,draw:()=>{
    let g="";
    kinds.forEach(([k,nm])=>{ if(KY[k]) g+=lbl(L-6,Math.max(KY[k][0]+7,(KY[k][0]+KY[k][1])/2+3),nm,"var(--mut)",9.5,"end",true); });
    rows.forEach(([gi,k,y0])=>{
      let runs="", i=i0;
      while(i<i1){ const c=covCol(covAt(d,gi,i)); let j=i; while(j+1<i1&&covCol(covAt(d,gi,j+1))===c) j++;
        if(c){ const xa=x(Math.max(b00+100*i,w0)), xb=x(Math.min(b00+100*(j+1),w1)); runs+='<rect x="'+xa.toFixed(1)+'" y="'+y0.toFixed(1)+'" width="'+Math.max(0.6,xb-xa).toFixed(1)+'" height="'+RH+'" fill="'+c+'"/>'; }
        i=j+1; }
      let pv=0,pi=i0; for(let q=i0;q<i1;q++){ const v=covAt(d,gi,q); if(v>pv){pv=v;pi=q;} }
      const er=covExonRest(d,co,gi);
      const tp=card(TG[gi][1]+" ("+TG[gi][3]+" samples)",[["mean over locus body",covF(bm[gi])],
        ["peak in window",covF(pv)+" at "+co.chrom+":"+ivx(b00+100*pi,b00+100*pi+100)],
        ["body exon bins : other body bins",er?covF(er[0])+" : "+covF(er[1]):"locus body has no GENCODE v50 exon"],
        ["hatched bins",UQ==null?"no Umap data":nLow+" of "+nBody+" body bins have < 50% unique 100-mers; coverage there depends on where the aligner placed shared reads"],
        ["unit","mean coverage per base per 10\u2079 aligned bases, mean over the group\u2019s samples (all reads)"]],covCol(Math.max(bm[gi],0.011))||"var(--maptrack)");
      g+='<g'+tipA(tp)+'><rect x="'+L+'" y="'+y0.toFixed(1)+'" width="'+(W-L-R)+'" height="'+RH+'" fill="var(--maptrack)"/>'+runs+'</g>';
    });
    return (nLow?COV_HATCH:"")+g+hatchRuns(0,yy);}});
  // tracks
  const sel=covSel(d), TH=104, top=6, bot=TH-4;
  let mx=0.1; sel.forEach(g=>{ for(let q=i0;q<i1;q++) mx=Math.max(mx,covAt(d,g,q)); });
  const lmax=Math.ceil(Math.log10(mx)), lmin=-2, yv=v=>bot-(Math.log10(Math.max(v,0.01))-lmin)/(lmax-lmin)*(bot-top);
  lanes.push({label:"",h:4,draw:()=>""});
  lanes.push({label:"coverage tracks",sub:"log scale",h:TH,draw:()=>{
    let g="";
    if(nLow){ let i=i0; while(i<i1){ if(!lowU(i)){ i++; continue; } let j=i; while(j+1<i1&&lowU(j+1)) j++;
      const xa=x(Math.max(b00+100*i,w0)), xb=x(Math.min(b00+100*(j+1),w1)); g+='<rect x="'+xa.toFixed(1)+'" y="0" width="'+Math.max(0.6,xb-xa).toFixed(1)+'" height="'+TH+'" fill="url(#covhatch)" opacity="0.6"/>'; i=j+1; } }
    for(let e=lmin;e<=lmax;e++){ const yy_=yv(Math.pow(10,e)); g+=line(L,yy_,W-R,yy_,"var(--axis)",0.4,"2,3")+lbl(W-R-2,yy_-2,e<0?String(Math.pow(10,e)).replace("0.","."):String(Math.pow(10,e)),"var(--mut)",9.5,"end",true); }
    sel.forEach((gi,s)=>{ let p=""; for(let q=i0;q<i1;q++){ const xa=x(Math.max(b00+100*q,w0)), xb=x(Math.min(b00+100*(q+1),w1)), yy_=yv(covAt(d,gi,q));
        p+=(q===i0?"M":"L")+xa.toFixed(1)+" "+yy_.toFixed(1)+"L"+xb.toFixed(1)+" "+yy_.toFixed(1); }
      g+='<path d="'+p+'" fill="none" stroke="'+COV_LINE[s%8]+'" stroke-width="1.3"/>'; });
    for(let q=i0;q<i1;q++){ const xa=x(Math.max(b00+100*q,w0)), xb=x(Math.min(b00+100*(q+1),w1));
      const tp=card("coverage at "+co.chrom+":"+ivx(b00+100*q,b00+100*q+100),sel.map(gi=>[TG[gi][1],covF(covAt(d,gi,q))]).concat(
        UQ==null?[]:[["unique 100-mers (Umap)",Math.round(100*UQ[q])+"% of the bin"+(UQ[q]<0.5?" \u2014 hatched: coverage depends on where shared reads were placed":"")]]),"var(--maptrack)");
      g+='<rect x="'+xa.toFixed(1)+'" y="0" width="'+Math.max(0.6,xb-xa).toFixed(1)+'" height="'+TH+'" fill="transparent"'+tipA(tp)+'/>'; }
    return g;}});
}

/* D85 catalog status / curation tier and D86 assembly-level group, shown under the identifier block. */
function statusLine(d){
  // One "status & caveats" box (stage-2 rebuild, user's choice 2026-11-30): each item is a one-line headline with its
  // details folded underneath. Class names (cstat, agrp, sgrp, leak, stalelist) are kept for the render tests.
  const c=d.cs, g=d.ag, items=[];
  if(c&&c.st&&c.st!=="main")
    items.push(cavItem("cstat filt","#8a8a92","<b>Filtered from the main catalog: "+esc(FILTERED_HEAD[c.st]||c.st)+"</b> \u2014 kept with all its data and identifiers; hidden from Browse unless \u201cinclude filtered loci\u201d is ticked",
      c.why?esc(c.why):""));
  else if(c&&c.tier==="registered_not_curated")
    items.push(cavItem("cstat","#8a8a92","<b>Registered, not curated</b> ("+esc(c.sc||"")+") \u2014 kept in the catalog and its annotation as a read sink; per-locus reconciliation is paused for this class",""));
  else if(c&&c.ex)
    items.push(cavItem("cstat","#8a8a92","In a registered-only class ("+esc(c.sc||"")+") but curated: "+esc(c.ex),""));
  if(g){
    const ms=(g.m||[]).slice(0,40).map(x=>'<a class="mono" href="#'+esc(x[0])+'">'+esc(x[1])+"</a>").join(", ");
    items.push(cavItem("agrp","#9bb7d4","<b>Assembly-level group "+esc(g.id)+"</b>: "+g.n+" loci that cannot be told apart at the assembly level",
      "Locus \u00b1 2 kb \u2265 99.5% identical; the grouped annotation treats them as one locus of effective length "+g.eff.toLocaleString()+" bp. Other members: "+ms+
      ((g.m||[]).length>40?" \u2026 ("+(g.m.length-40)+" more)":"")));
  }
  items.push(...sensItems(d), ...leakItems(d));
  const st=staleList(d); if(st) items.push(st);
  return items.length?'<div class="caveats"><div class="cavh">Status &amp; caveats</div>'+items.join("")+"</div>":"";
}
/* One caveat row: headline always visible; body (if any) folded. */
function cavItem(cls,col,head,body){
  return body?'<details class="note cav '+cls+'" style="border-left-color:'+col+'"><summary>'+head+'</summary><div class="cavb">'+body+"</div></details>"
             :'<div class="note cav '+cls+'" style="border-left-color:'+col+'">'+head+"</div>";
}
/* ---- stage-2 rebuild (2026-11-30) ----------------------------------------------------------- */
const FILTERED_HEAD={filtered_malr:"ERVL-MaLR (clade out of scope)",filtered_no_internal_evidence:"no internal ERV evidence",filtered_ltr_only:"LTR-only"};
/* Sensitivity groups (D88; DC-40 items 1-2, DC-42 cap). One line per assembly; each member carries its direct-edge
   evidence in a tooltip. Members with no direct edge are linked through another member of the group. */
const SG_AGREE={sim_and_ccle:"confirmed in CCLE reads",sim_only_ccle_lower:"lower in CCLE reads",
  sim_only_no_ccle_coverage:"no CCLE coverage",sim_only_no_short_read_data:"no short-read data (T2T)"};
function sensItems(d){
  return (d.sg||[]).map(g=>{
    const ms=(g.m||[]).slice(0,40).map(x=>{ const tip=x.length>2?"simulated 2\u00d7150 tie share "+x[2].toFixed(2)+"\u2013"+x[3].toFixed(2)+"; "+(SG_AGREE[x[4]]||x[4]):
      "no direct edge: grouped through another member";
      return '<a class="mono" href="#'+esc(x[0])+'" title="'+esc(tip)+'">'+esc(x[1])+"</a>"+(x.length>2&&x[4]==="sim_and_ccle"?'<sup title="confirmed in CCLE reads">\u2713</sup>':""); }).join(", ");
    return cavItem("sgrp","#4BA3A3","<b>Sensitivity group "+esc(g.id)+" ("+(g.asm==="t2t"?"T2T":"hg38")+")</b>: "+g.n+" loci that simulated 2\u00d7150 reads cannot tell apart",
      "At least half the reads of each align as well at the other (D88). Quantify per locus; for differential expression, re-quantify with the sensitivity-group GTF and check that the result holds. "+
      "Other members (hover for the evidence; \u2713 = confirmed in CCLE reads): "+ms+((g.m||[]).length>40?" \u2026 ("+(g.m.length-40)+" more)":"")); });
}
/* Unannotated twins (D88; DC-40 item 5, DC-43 threshold 0.5). */
function leakItems(d){
  const T=d.tw||{}, out=[];
  for(const a of ["hg38","t2t"]){ const t=T[a]; if(!t||t[0]<LEAK_FLAG) continue;
    const parts=[t[1]?t[1]+" to filtered catalog loci":"",t[2]?t[2]+" to RepeatMasker LTRs outside the catalog":"",t[3]?t[3]+" to other sequence":""].filter(Boolean).join(", ");
    out.push(cavItem("leak","#D55E00","<b>Reads leak outside the catalog ("+(a==="t2t"?"T2T":"hg38")+")</b>: about "+Math.round(100*t[0])+"% of simulated reads from this locus",
      "About "+Math.round(100*t[0])+"% of simulated 2\u00d7150 reads from this locus align as well at sequence that is not a main-catalog feature"+(parts?" (read pairs: "+parts+")":"")+
      (t[4]?"; most often near "+esc(t[4]):"")+". A quantifier assigns such reads to no feature or splits them, so this locus\u2019s counts are low by up to that share.")); }
  return out;
}
const LEAK_FLAG=0.5;
/* Stale layers. Each entry: label, panels whose title matches, drawn (true) or listed only. */
const STALE_LAYERS={
  tissue_profile_layer:["tissue profile (100-bp bins)",[/^Locus map/,/^Primary tissues/]],
  coverage_layer:["tissue coverage lanes",[/^Locus map/]],
  tissue_dashboard:["tissue detection and own splicing",[/^Primary tissues/]],
  tissue_top_samples:["highest samples per tissue",[/^Primary tissues/]],
  strand_evidence_layer:["stranded RNA (ENCODE, Blueprint)",[/^Primary tissues/]],
  locus_tx_context:["genomic context (GENCODE)",[/^Primary tissues/]],
  gene_expression_layer:["expression of genes at the locus",[/^Expression of genes/]],
  rna_atlas_layer:["RNA Atlas (Telescope TPM)",[/^RNA Atlas/]],
  ccle_layer:["CCLE (Telescope, 31-mer)",[/^CCLE expression/,/^Locus map/]],
  locus_splice_tier:["Snaptron splice tier",[/^Locus$/]],
  locus_structure:["structure and category",[/^Locus$/]],
  locus_structural_polymorphism:["pangenome structural calls",[/^Population structure/]],
  locus_structural_genotype:["per-haplotype calls",[/^Population structure/]],
  locus_copy_number:["copy number",[/^Population structure/]],
  locus_mappability:["mappability lanes (Umap, pm151)",[/^Locus map/]],
  locus_fantom5:["FANTOM5 CAGE peaks",[/^Locus map/]],
  locus_orf_refscan:["six-frame ORF scan",[/^Locus map/]],
  locus_orf_novel:["novel ORFs (HPRC)",[/^Locus map/]],
  locus_repeat:["RepeatMasker lane",[/^Locus map/]],
  alias_interval:["alias band",[/^Locus map/,/^Aliases/]],
  aln_crossgenome:["hg38\u2013T2T alignment",[/^Coordinates/]],
  hit_gene:["overlapping genes",[/^Overlapping genes/]],
  hit_dfam_hs1:["Dfam hits (T2T)",[/^Dfam best alignment/]],
  hit_dfam_rm:["Dfam hits",[/^Dfam best alignment/]],
  hit_hervarium_int:["HERVarium elements",[/^HERVarium elements/]],
  missillac_locus_map:["ERV Navigator records",[/^ERV Navigator/]],
  locus_rm_element:["shared RepeatMasker elements",[/^Group/]],
  locus_group_member:["group membership",[]], locus_nofeature_twin:["unannotated-twin share",[]]};
/* [layer, reason, recorded_on, detected?] for this locus: catalog flags plus the detected profile-window mismatch. */
function staleRows(d){
  const rows=(d.sl||[]).map(x=>[x[0],x[1],x[2],0]);
  if(d.sd!=null) for(const L of ["tissue_profile_layer","coverage_layer"])
    rows.push([L,"detected, not flagged: the stored 100-bp window is "+Math.abs(d.sd).toLocaleString()+" bp "+(d.sd>0?"longer":"shorter")+
      " than the current hg38 extent \u00b1 5 kb, so bins are drawn displaced from the features above them","",1]);
  return rows;
}
function staleShort(r){ return r[3]?"displaced window (detected, not flagged)":String(r[1]).split(/;\s*/)[0]; }
function staleList(d){
  const rows=staleRows(d); if(!rows.length) return "";
  const nL=new Set(rows.map(r=>r[0])).size;
  return '<details class="note cav stalelist" id="stalelist" data-sec="stale" style="border-left-color:#e0b787"><summary><b>'+nL+" evidence layer"+(nL>1?"s":"")+
    " computed on an earlier extent or segment set</b> \u2014 shown, and marked in each panel; recomputed before release</summary><table>"+
    rows.map(r=>{ const S=STALE_LAYERS[r[0]]; return "<tr><td>"+esc(S?S[0]:r[0])+' <span class="m mono">'+esc(r[0])+"</span></td><td>"+
      esc(r[1])+(r[2]?' <span class="m">('+esc(r[2])+")</span>":"")+(S&&!S[1].length?' <span class="m">not drawn on this page</span>':"")+"</td></tr>"; }).join("")+
    "</table></details>";
}
/* Per-panel note, added by decorate(). */
function staleNote(d,title){
  const hit=staleRows(d).filter(r=>{ const S=STALE_LAYERS[r[0]]; return S&&S[1].some(rx=>rx.test(title)); });
  if(!hit.length) return "";
  const by=new Map(); hit.forEach(r=>{ const k=STALE_LAYERS[r[0]][0]; if(!by.has(k)) by.set(k,new Set()); by.get(k).add(staleShort(r)); });
  return '<div class="note stale"><b>Computed on an earlier geometry</b>: '+[...by].map(([k,v])=>esc(k)+' <span class="m">('+esc([...v].join("; "))+")</span>").join(" \u00b7 ")+
    ' \u2014 <a data-go="stale" href="#">all stale layers</a></div>';
}
