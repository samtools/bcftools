/*  plugins/lof.c -- LOFTEE confidence of the loss-of-function consequences of bcftools csq.

    A reimplementation of the LOFTEE plugin of Ensembl VEP (v1.0.4_GRCh38,
    https://github.com/konradjk/loftee) for the consequences in INFO/BCSQ. Each
    stop_gained, frameshift, splice_donor and splice_acceptor consequence of a
    transcript of biotype protein_coding is high confidence (HC) unless one of
    the LOFTEE filters applies, which makes it low confidence (LC). The flags are
    only informative. They go to INFO/LOF, INFO/LOF_FILTERS and INFO/LOF_FLAGS.
    As in LOFTEE, the other coding biotypes are not assessed: protein_coding_LoF,
    nonsense_mediated_decay, non_stop_decay, polymorphic_pseudogene and the IG
    and TR genes.

    Where this differs from LOFTEE:
        - the filters and flags are in lower case, like the consequences of
          bcftools csq
        - the transcripts come from the GFF3 given to bcftools csq, Ensembl or
          GENCODE, rather than from the Ensembl API
        - end_trunc follows LOFTEE-2 (the relaxed cutoffs of the gnomAD v4
          flagship paper) instead of the GERP-weighted distance to the stop
          codon, unless --gerp is given, and start_trunc filters a truncation
          too close to the start of the CDS, as LOFTEE-2 does
        - for a frameshift, start_trunc is measured from the new stop codon,
          located from the protein predicted by csq, and stop_end_trunc filters
          a frameshift outside the region of the LOFTEE-2 end_trunc whose new
          stop codon falls inside it
        - the 50 bp rule of end_trunc is measured to the last exon of the
          transcript, which can follow the last coding exon: an exon junction
          in the 3' UTR makes a stop upstream of it a target of NMD
        - there are no splice predictions (MaxEntScan, de novo donors), so no
          OS consequences
        - the PhyloCSF, ancestral allele and incomplete CDS checks are always
          on. A CDS is incomplete if the GFF phase trims it or if the reference
          lacks its start or stop codon

    INFO/LOF_REGION adds the NMD region of the premature stop codon, as defined in
    Blakes et al., Regional nonsense constraint offers biological and clinical
    insights into genetic disease, Nat Commun 17, 3152 (2026).

    With --gerp, end_trunc is that of LOFTEE instead: within 50 bp of the last
    coding exon by LOFTEE's distance and with a GERP-weighted distance of -58 or
    less. The scores come from a file made by misc/lof-gerp.py from the GERP
    bigWig file of LOFTEE, with the zoom records Jim Kent's bigWig library
    averages the scores from, so that the distances are computed as in LOFTEE,
    including that its distance runs through the exons of the 3' UTR and that
    the stop codon is the end of the CDS given in the GFF. start_trunc and
    stop_end_trunc do not change: stop_end_trunc still filters only a frameshift
    outside the region of the LOFTEE-2 end_trunc, so that a frameshift inside it
    is left to the end_trunc of LOFTEE.

    With --info, INFO/LOF_INFO gives the values behind the filters and flags, as
    LoF_info does in LOFTEE: the distances of the truncation filters, the PhyloCSF
    scores of the exon (LOFTEE's ANN_ORF and MAX_ORF, or PHYLOCSF_TOO_SHORT when the
    exon has none) and the size of the intron (INTRON_SIZE).
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include <getopt.h>
#include <inttypes.h>
#include <htslib/hts.h>
#include <htslib/vcf.h>
#include <htslib/faidx.h>
#include <htslib/kstring.h>
#include <htslib/kseq.h>
#include <htslib/khash_str2int.h>
#include <htslib/tbx.h>
#include <limits.h>
#include "bcftools.h"
#include "regidx.h"
#include "gff.h"

// The relaxed LOFTEE-2 cutoffs: a stop gain or a frameshift must be further than this many bases from
#define MIN_DIST_LAST_EXON      50      // the start of the last exon (the 50 bp rule)
#define MIN_DIST_CDS_START      50      // the start of the CDS
#define MIN_DIST_CDS_START_1EX 250      // the start of the CDS, single-exon transcripts
#define MIN_DIST_TSCRIPT_END   200      // the end of the transcript, single-exon transcripts

#define MIN_INTRON_SIZE 15

// LOFTEE's end_trunc with --gerp: a GERP-weighted distance to the stop codon of at most this
#define GERP_END_TRUNC  -58

// The NMD regions of Blakes et al., in the order they take precedence
#define NMD_START_PROXIMAL  150     // start_proximal: at most this many bases from the start of the CDS
#define NMD_PENULTIMATE      50     // distal: the last exon, and at most this upstream of the junction before it
#define NMD_LONG_EXON       400     // long_exon: more than this upstream of the next exon junction

#define LOF_STOP_GAINED  1
#define LOF_FRAMESHIFT   2
#define LOF_DONOR        4
#define LOF_ACCEPTOR     8

#define FLAG   0
#define FILTER 1

typedef struct
{
    uint32_t beg, end;      // 0-based, inclusive
    int tbeg;               // offset of the exon's first base in the spliced transcript
}
exon_t;

// Exons and CDS of a transcript in the transcript orientation, made on first use and kept in gf_tscript_t.aux
typedef struct
{
    int nexon, tlen, ok;
    exon_t *exon;
    int cds_tbeg, cds_tend;     // the CDS as transcript offsets, including the stop codon
    int cds_ibeg;               // the first coding exon
    uint32_t cds_beg, cds_end;  // the CDS in genomic coordinates
    uint32_t gff_beg, gff_end;  // the CDS as given in the GFF, with or without the stop codon
    int incomplete;
}
tscript_t;

typedef struct
{
    int nexon;
    double *orf, *max;      // corresponding_orf_score and max_score by exon, NAN if missing
}
phylocsf_t;

typedef struct
{
    uint32_t beg, end;      // reference bases changed by the variant, both flanking bases of an insertion
    uint32_t pos;           // the first changed base, the position LOFTEE measures distances from
    char ref, alt;          // alleles of an SNV, 0 otherwise
}
variant_t;

// One INFO/BCSQ consequence: Consequence|gene|transcript|biotype|strand|amino_acid_change|dna_change
typedef struct
{
    int type;               // LOF_* bits
    char *tscript, *aa, *dna;
}
bcsq_t;

typedef struct
{
    int off, dlen;          // an indel shifts the CDS offsets past off by dlen
}
indel_t;

// Where a stop gain or a frameshift truncates a transcript, as transcript offsets and exon indexes
typedef struct
{
    int var, ivar;          // the variant, or the first base of the next exon if it starts in an intron
    int stop, istop;        // the premature stop codon: the variant for a stop gain, the new stop for a frameshift
}
ptc_t;

// GERP scores and zoom records made by misc/lof-gerp.py from a bigWig file
typedef struct
{
    char *fname;
    htsFile *fp;
    tbx_t *tbx;
    int *zoom, nzoom;       // the reduction levels of the bigWig file, in its order
    void *chroms;           // the chromosomes of the bigWig file
    kstring_t line;
}
gerp_t;

typedef struct
{
    bcf_hdr_t *hdr_in, *hdr_out;
    char *csq_tag;
    gff_t *gff;
    regidx_t *idx_tscript, *idx_exon;
    regitr_t *itr_tscript, *itr_exon;
    faidx_t *ref, *anc;
    void *phylo_idx;        // transcript id without the version -> index to phylo
    phylocsf_t *phylo;
    int nphylo, mphylo;
    int rid;                // the current chromosome and its names in the GFF and the fasta files
    const char *chr_gff, *chr_ref, *chr_anc, *chr_gerp;
    kstring_t chr_gff_str, chr_ref_str, chr_anc_str, chr_gerp_str;
    char *bcsq;
    int mbcsq;
    kstring_t lof, filters, flags, region, info;    // INFO tags of the current record
    kstring_t csq_filters, csq_flags, csq_info;     // of the current consequence
    int write_info;                                 // --info: INFO/LOF_INFO
    gerp_t *gerp;                                   // --gerp: LOFTEE's end_trunc
    int gerp_tid;                                   // the current chromosome in the GERP file
    const char *csq_region;
    kstring_t tmp;
    indel_t *indel;
    int nindel, mindel;
    int nmultiallelic, nunknown_tscript, nno_ancestral;
}
args_t;

static args_t args;

const char *about(void)
{
    return "LOFTEE confidence (HC/LC) of the loss-of-function consequences of bcftools csq.\n";
}

const char *usage(void)
{
    return
        "\n"
        "About: Assess the loss-of-function consequences of bcftools csq like the LOFTEE plugin of VEP.\n"
        "       Adds INFO/LOF with HC or LC, INFO/LOF_FILTERS with the LOFTEE filters that make it LC,\n"
        "       INFO/LOF_FLAGS with the informative LOFTEE flags and INFO/LOF_REGION with the NMD region of\n"
        "       the premature stop codon (Blakes et al. 2026), one value per INFO/BCSQ consequence and '.'\n"
        "       for consequences that are not a loss of function or have no filters or flags. Only\n"
        "       transcripts of biotype protein_coding are assessed, as by LOFTEE. With --info, also\n"
        "       INFO/LOF_INFO with the values behind the filters and flags, like LoF_info of LOFTEE.\n"
        "       Works with local and haplotype-aware csq output; a compound consequence is assessed\n"
        "       where csq prints it, and the \"@POS\" references to it are '.'. Multiallelic records are\n"
        "       skipped, split them before running bcftools csq.\n"
        "Usage: bcftools +lof [General Options] -- [Plugin Options]\n"
        "Options:\n"
        "   run \"bcftools plugin\" for a list of common options\n"
        "\n"
        "Plugin options:\n"
        "   -a, --ancestral FILE        Ancestral sequence indexed by samtools faidx, e.g. human_ancestor.fa.gz\n"
        "   -c, --custom-tag STRING     The INFO tag written by bcftools csq [BCSQ]\n"
        "   -f, --fasta-ref FILE        Reference sequence in fasta format\n"
        "       --force                 Skip transcripts with an inconsistent CDS phase, as bcftools csq --force\n"
        "       --gerp FILE             end_trunc as in LOFTEE instead of LOFTEE-2: by LOFTEE's distance from the stop\n"
        "                               codon less the coding length of its exon, at most 50 bp, and a GERP-weighted\n"
        "                               distance of at most -58, from GERP scores made by lof-gerp.py (see below).\n"
        "                               start_trunc and stop_end_trunc do not change\n"
        "   -g, --gff-annot FILE        The GFF3 annotation given to bcftools csq, Ensembl or GENCODE\n"
        "       --info                  Add INFO/LOF_INFO, key:value pairs per consequence separated by '&':\n"
        "                                 dist_last_exon       the LOFTEE-2 distance of the variant from the\n"
        "                                                      start of the last exon (end_trunc,\n"
        "                                                      stop_end_trunc)\n"
        "                                 stop_dist_last_exon  the same for the new stop codon of a frameshift\n"
        "                                                      (stop_end_trunc)\n"
        "                                 dist_cds_start       the LOFTEE-2 distance of the premature stop codon\n"
        "                                                      from the start of the CDS (start_trunc)\n"
        "                                 dist_tscript_end     the distance of the variant from the end of a\n"
        "                                                      single-exon transcript (end_trunc)\n"
        "                                 ann_orf, max_orf     the PhyloCSF scores of the exon, or\n"
        "                                 phylocsf_too_short   if it has none, as in LOFTEE (phylocsf_*)\n"
        "                                 intron_size          the size of the intron (small_intron)\n"
        "                               With --gerp, end_trunc has LOFTEE's gerp_dist, bp_dist, dist_from_last_exon\n"
        "                               and 50_bp_rule instead, and dist_last_exon is given for frameshifts only\n"
        "   -p, --phylocsf FILE         PhyloCSF scores of the exons, tab-delimited with a header naming the\n"
        "                               columns transcript, exon, corresponding_orf_score and max_score\n"
        "\n"
        "Example:\n"
        "   # the PhyloCSF scores from the SQLite database of LOFTEE\n"
        "   sqlite3 -header -separator $'\\t' loftee.sql 'SELECT * FROM phylocsf_summary' | bgzip > phylocsf.tsv.gz\n"
        "\n"
        "   # the GERP scores for --gerp, from the GERP bigWig file of LOFTEE and the GFF3 given to csq and +lof\n"
        "   lof-gerp.py -g annot.gff3.gz gerp_conservation_scores.homo_sapiens.GRCh38.bw | bgzip > gerp.tsv.gz\n"
        "   tabix -p bed gerp.tsv.gz\n"
        "\n"
        "   bcftools csq -l -f ref.fa -g annot.gff3.gz in.vcf.gz -Ou | \\\n"
        "       bcftools +lof -Oz -o out.vcf.gz -- -f ref.fa -g annot.gff3.gz -a human_ancestor.fa.gz -p phylocsf.tsv.gz\n"
        "\n";
}

static inline char complement(char c)
{
    switch (c)
    {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
    }
    return 'N';
}

// Fetch the bases beg..end (0-based, inclusive) in upper case, reverse complemented for the reverse
// strand. The output must have room for end-beg+2 bytes. Returns -1 if not all bases are in the fasta
static int fetch_seq(faidx_t *fai, const char *chr, uint32_t beg, uint32_t end, int strand, char *out)
{
    hts_pos_t i, len;
    char *seq = faidx_fetch_seq64(fai, chr, beg, end, &len);
    if ( !seq || len != end - beg + 1 ) { free(seq); return -1; }
    for (i=0; i<len; i++)
    {
        char base = toupper((unsigned char)seq[strand==STRAND_REV ? len-i-1 : i]);
        out[i] = strand==STRAND_REV ? complement(base) : base;
    }
    out[len] = 0;
    free(seq);
    return 0;
}

static inline int is_stop(const char *codon)
{
    return !strcmp(codon,"TAA") || !strcmp(codon,"TAG") || !strcmp(codon,"TGA");
}

// Transcript offset of a genomic position, -1 if not in an exon
static int tscript_offset(gf_tscript_t *tr, tscript_t *tx, uint32_t pos, int *iexon)
{
    int i;
    for (i=0; i<tx->nexon; i++)
    {
        exon_t *exon = &tx->exon[i];
        if ( pos < exon->beg || pos > exon->end ) continue;
        if ( iexon ) *iexon = i;
        return exon->tbeg + (tr->strand==STRAND_FWD ? pos - exon->beg : exon->end - pos);
    }
    return -1;
}

// The exon of a transcript offset, 0 <= toff < tlen
static int tscript_exon(tscript_t *tx, int toff)
{
    int i = tx->nexon - 1;
    while ( i>0 && tx->exon[i].tbeg > toff ) i--;
    return i;
}

// Genomic position of a transcript offset
static uint32_t tscript_pos(gf_tscript_t *tr, tscript_t *tx, int toff, int *iexon)
{
    int i = tscript_exon(tx, toff);
    if ( iexon ) *iexon = i;
    exon_t *exon = &tx->exon[i];
    return tr->strand==STRAND_FWD ? exon->beg + (toff - exon->tbeg) : exon->end - (toff - exon->tbeg);
}

// Bases toff..toff+len-1 of the spliced transcript
static int tscript_seq(gf_tscript_t *tr, tscript_t *tx, int toff, int len, char *out)
{
    if ( toff < 0 || toff + len > tx->tlen ) return -1;
    int n = 0;
    while ( n < len )
    {
        int i;
        uint32_t pos = tscript_pos(tr, tx, toff + n, &i);
        exon_t *exon = &tx->exon[i];
        int nbases = exon->tbeg + (exon->end - exon->beg + 1) - (toff + n);
        if ( nbases > len - n ) nbases = len - n;
        uint32_t beg = tr->strand==STRAND_FWD ? pos : pos - nbases + 1;
        if ( fetch_seq(args.ref, args.chr_ref, beg, beg + nbases - 1, tr->strand, out + n) < 0 ) return -1;
        n += nbases;
    }
    return 0;
}

static tscript_t *tscript_get(gf_tscript_t *tr)
{
    if ( tr->aux ) return (tscript_t*) tr->aux;

    tscript_t *tx = calloc(1, sizeof(*tx));
    tr->aux = tx;
    if ( !tr->ncds || !tr->nexons ) return tx;

    // gff.c numbers the exons in the transcript orientation
    tx->nexon = tr->nexons;
    tx->exon  = calloc(tx->nexon, sizeof(*tx->exon));
    int i, n = 0;
    if ( regidx_overlap(args.idx_exon, args.chr_gff, tr->beg, tr->end, args.itr_exon) )
    {
        while ( regitr_overlap(args.itr_exon) )
        {
            gf_exon_t *exon = regitr_payload(args.itr_exon, gf_exon_t*);
            if ( exon->tr != tr || exon->iexon >= tx->nexon ) continue;
            tx->exon[exon->iexon].beg = exon->beg;
            tx->exon[exon->iexon].end = exon->end;
            n++;
        }
    }
    if ( n != tx->nexon ) return tx;
    for (i=0; i<tx->nexon; i++)
    {
        tx->exon[i].tbeg = tx->tlen;
        tx->tlen += tx->exon[i].end - tx->exon[i].beg + 1;
    }

    uint32_t beg = UINT32_MAX, end = 0;
    for (i=0; i<tr->ncds; i++)
    {
        gf_cds_t *cds = tr->cds[i];
        if ( !cds->len ) continue;
        if ( beg > cds->beg ) beg = cds->beg;
        if ( end < cds->beg + cds->len - 1 ) end = cds->beg + cds->len - 1;
    }
    int fwd = tr->strand==STRAND_FWD;
    tx->gff_beg  = beg;
    tx->gff_end  = end;
    tx->cds_tbeg = tscript_offset(tr, tx, fwd ? beg : end, NULL);
    tx->cds_tend = tscript_offset(tr, tx, fwd ? end : beg, NULL);
    if ( tx->cds_tbeg < 0 || tx->cds_tend < tx->cds_tbeg ) return tx;

    // The CDS includes the stop codon in Ensembl and GENCODE GFF3 files, but GTF-style annotations leave it out
    char codon[4];
    int has_stop = !tscript_seq(tr, tx, tx->cds_tend - 2, 3, codon) && is_stop(codon);
    if ( !has_stop && !tr->trim && !tscript_seq(tr, tx, tx->cds_tend + 1, 3, codon) && is_stop(codon) )
    {
        tx->cds_tend += 3;
        has_stop = 1;
    }
    int has_start = !tscript_seq(tr, tx, tx->cds_tbeg, 3, codon) && !strcmp(codon,"ATG");
    tx->incomplete = tr->trim || !has_start || !has_stop;

    beg = tscript_pos(tr, tx, tx->cds_tbeg, &tx->cds_ibeg);
    end = tscript_pos(tr, tx, tx->cds_tend, NULL);
    tx->cds_beg = fwd ? beg : end;
    tx->cds_end = fwd ? end : beg;
    tx->ok = 1;
    return tx;
}

static void tscript_destroy(void)
{
    regitr_t *itr = regitr_init(args.idx_tscript);
    while ( regitr_loop(itr) )
    {
        gf_tscript_t *tr = regitr_payload(itr, gf_tscript_t*);
        tscript_t *tx = (tscript_t*) tr->aux;
        if ( !tx ) continue;
        free(tx->exon);
        free(tx);
        tr->aux = NULL;
    }
    regitr_destroy(itr);
}

static gf_tscript_t *find_tscript(const char *id, variant_t *var)
{
    if ( !args.chr_gff || !regidx_overlap(args.idx_tscript, args.chr_gff, var->beg, var->end, args.itr_tscript) ) return NULL;
    while ( regitr_overlap(args.itr_tscript) )
    {
        gf_tscript_t *tr = regitr_payload(args.itr_tscript, gf_tscript_t*);
        if ( !strcmp(id, gff_id2string(args.gff, transcript, tr->id)) ) return tr;
    }
    return NULL;
}

// Split a line on tabs in place. Unlike ksplit, keeps the empty fields
static int split_tabs(char *str, char ***col, int *mcol)
{
    int n = 0;
    while ( 1 )
    {
        hts_expand(char*, n+1, *mcol, *col);
        (*col)[n++] = str;
        if ( !(str = strchr(str,'\t')) ) break;
        *str++ = 0;
    }
    return n;
}

static void phylocsf_init(const char *fname)
{
    htsFile *fp = hts_open(fname, "r");
    if ( !fp ) error("Failed to read %s\n", fname);

    kstring_t str = {0,0,0};
    char **col = NULL;
    int mcol = 0, nline = 1, i, n;
    int itr = -1, iex = -1, iorf = -1, imax = -1;
    if ( hts_getline(fp, KS_SEP_LINE, &str) <= 0 ) error("Failed to read %s\n", fname);
    n = split_tabs(str.s, &col, &mcol);
    for (i=0; i<n; i++)
    {
        char *name = col[i];
        if ( !i && *name=='#' ) name++;
        if ( !strcmp(name,"transcript") ) itr = i;
        else if ( !strcmp(name,"exon") ) iex = i;
        else if ( !strcmp(name,"corresponding_orf_score") ) iorf = i;
        else if ( !strcmp(name,"max_score") ) imax = i;
    }
    if ( itr<0 || iex<0 || iorf<0 || imax<0 )
        error("The header of %s must name the columns transcript, exon, corresponding_orf_score and max_score\n", fname);

    args.phylo_idx = khash_str2int_init();
    while ( hts_getline(fp, KS_SEP_LINE, &str) > 0 )
    {
        nline++;
        n = split_tabs(str.s, &col, &mcol);
        if ( n <= itr || n <= iex || n <= iorf || n <= imax ) error("Too few columns at line %d of %s\n", nline, fname);

        char *id = col[itr], *orf = col[iorf], *max = col[imax], *end;
        int iexon = strtol(col[iex], &end, 10);
        if ( *end || iexon < 1 ) error("Could not parse the exon number at line %d of %s\n", nline, fname);

        // A missing score is an empty, NULL or NA field
        double orf_score = strtod(orf, &end);
        if ( end==orf || *end ) continue;
        double max_score = strtod(max, &end);
        if ( end==max || *end ) max_score = NAN;

        id[strcspn(id,".")] = 0;
        int idx;
        if ( khash_str2int_get(args.phylo_idx, id, &idx) < 0 )
        {
            idx = args.nphylo++;
            hts_expand0(phylocsf_t, args.nphylo, args.mphylo, args.phylo);
            khash_str2int_set(args.phylo_idx, strdup(id), idx);
        }
        phylocsf_t *phylo = &args.phylo[idx];
        if ( iexon > phylo->nexon )
        {
            phylo->orf = realloc(phylo->orf, iexon * sizeof(*phylo->orf));
            phylo->max = realloc(phylo->max, iexon * sizeof(*phylo->max));
            for (i=phylo->nexon; i<iexon; i++) phylo->orf[i] = phylo->max[i] = NAN;
            phylo->nexon = iexon;
        }
        phylo->orf[iexon-1] = orf_score;
        phylo->max[iexon-1] = max_score;
    }
    if ( hts_close(fp)!=0 ) error("Close failed: %s\n", fname);
    free(str.s);
    free(col);
}

static void phylocsf_destroy(void)
{
    int i;
    for (i=0; i<args.nphylo; i++)
    {
        free(args.phylo[i].orf);
        free(args.phylo[i].max);
    }
    free(args.phylo);
    khash_str2int_destroy_free(args.phylo_idx);
}

// The GFF and fasta files may name chromosomes with or without the "chr" prefix, independently of the VCF
/*
    The file of misc/lof-gerp.py: a bgzipped, tabix-indexed table of the scores (level 0) and zoom
    records (level N, the reduction) of a bigWig file in the exons of a GFF (the regions of level -1),
    with the zoom levels and the chromosomes of the bigWig file in the header.
*/
static void gerp_init(const char *fname)
{
    gerp_t *gerp = calloc(1, sizeof(*gerp));
    gerp->fname  = strdup(fname);
    gerp->chroms = khash_str2int_init();
    if ( !(gerp->fp = hts_open(fname, "r")) ) error("Failed to open %s\n", fname);
    if ( !(gerp->tbx = tbx_index_load(fname)) ) error("Failed to load the index of %s, run \"tabix -p bed %s\"\n", fname, fname);

    int version = 0, mzoom = 0;
    while ( hts_getline(gerp->fp, KS_SEP_LINE, &gerp->line) >= 0 && gerp->line.s[0]=='#' )
    {
        char *str = gerp->line.s;
        if ( !strncmp(str, "##lof_gerp=", 11) ) version = atoi(str + 11);
        else if ( !strncmp(str, "##zoom_levels=", 14) )
        {
            str += 14;
            while ( *str )
            {
                char *end;
                int zoom = strtol(str, &end, 10);
                if ( end==str || zoom < 1 ) error("Could not parse the zoom levels of %s: %s\n", fname, gerp->line.s);
                hts_expand(int, gerp->nzoom+1, mzoom, gerp->zoom);
                gerp->zoom[gerp->nzoom++] = zoom;
                str = *end==',' ? end + 1 : end;
            }
        }
        else if ( !strncmp(str, "##chrom=", 8) )
        {
            char *colon = strrchr(str + 8, ':');
            if ( !colon ) error("Could not parse the chromosome of %s: %s\n", fname, gerp->line.s);
            *colon = 0;
            if ( !khash_str2int_has_key(gerp->chroms, str + 8) ) khash_str2int_inc(gerp->chroms, strdup(str + 8));
        }
    }
    if ( version!=1 ) error("The file %s was not made by lof-gerp.py\n", fname);
    args.gerp = gerp;
}
static void gerp_destroy(void)
{
    gerp_t *gerp = args.gerp;
    if ( !gerp ) return;
    if ( hts_close(gerp->fp)!=0 ) error("Close failed: %s\n", gerp->fname);
    tbx_destroy(gerp->tbx);
    khash_str2int_destroy_free(gerp->chroms);
    free(gerp->zoom);
    free(gerp->line.s);
    free(gerp->fname);
    free(gerp);
}

static int gff_has(void *gff, const char *chr) { return gff_has_seq((gff_t*)gff, chr); }
static int fai_has(void *fai, const char *chr) { return faidx_has_seq((faidx_t*)fai, chr); }
static int gerp_has(void *gerp, const char *chr) { return khash_str2int_has_key(((gerp_t*)gerp)->chroms, chr); }

static const char *find_chr(const char *chr, int (*has_chr)(void*,const char*), void *db, kstring_t *str)
{
    str->l = 0;
    if ( !strcmp(chr,"MT") ) kputs("chrM", str);
    else if ( !strcmp(chr,"chrM") ) kputs("MT", str);
    else if ( !strncmp(chr,"chr",3) ) kputs(chr+3, str);
    else ksprintf(str, "chr%s", chr);

    if ( has_chr(db, chr) ) return chr;
    if ( has_chr(db, str->s) ) return str->s;
    return NULL;
}

static void set_chr(int rid)
{
    if ( args.rid==rid ) return;
    args.rid = rid;
    const char *chr = bcf_hdr_id2name(args.hdr_in, rid);
    args.chr_gff = find_chr(chr, gff_has, args.gff, &args.chr_gff_str);
    args.chr_ref = find_chr(chr, fai_has, args.ref, &args.chr_ref_str);
    args.chr_anc = find_chr(chr, fai_has, args.anc, &args.chr_anc_str);
    if ( args.gerp )
    {
        args.chr_gerp = find_chr(chr, gerp_has, args.gerp, &args.chr_gerp_str);
        args.gerp_tid = args.chr_gerp ? tbx_name2id(args.gerp->tbx, args.chr_gerp) : -1;
    }
}

static void variant_init(variant_t *var, bcf1_t *rec)
{
    const char *ref = rec->d.allele[0], *alt = rec->d.allele[1];
    int rlen = strlen(ref), alen = strlen(alt);

    var->ref = var->alt = 0;
    if ( rlen==1 && alen==1 ) var->ref = toupper((unsigned char)*ref), var->alt = toupper((unsigned char)*alt);

    var->beg = rec->pos;
    var->end = rec->pos + rlen - 1;
    if ( rlen!=alen && toupper((unsigned char)*ref)==toupper((unsigned char)*alt) )
    {
        if ( rlen > 1 ) var->beg++;     // skip the padding base of a deletion
        else var->end++;                // an insertion touches the bases on both sides
    }
    var->pos = rlen < alen ? var->end : var->beg;
}

static void add_tag(const char *tag, int is_filter)
{
    kstring_t *str = is_filter ? &args.csq_filters : &args.csq_flags;
    if ( str->l ) kputc('&', str);
    kputs(tag, str);
}

// A key:value pair of INFO/LOF_INFO, or a key alone if value is NULL
static void add_info(const char *key, const char *value)
{
    if ( !args.write_info ) return;
    if ( args.csq_info.l ) kputc('&', &args.csq_info);
    kputs(key, &args.csq_info);
    if ( value ) { kputc(':', &args.csq_info); kputs(value, &args.csq_info); }
}
static void add_info_int(const char *key, int value)
{
    if ( !args.write_info ) return;
    args.tmp.l = 0;
    kputw(value, &args.tmp);
    add_info(key, args.tmp.s);
}
static void add_info_score(const char *key, double value)
{
    if ( !args.write_info ) return;
    args.tmp.l = 0;
    if ( isnan(value) ) kputc('.', &args.tmp);
    else ksprintf(&args.tmp, "%.15g", value);     // as in the PhyloCSF file, up to trailing zeros
    add_info(key, args.tmp.s);
}

// The first exon in the transcript order that the variant overlaps, -1 if none
static int find_exon(tscript_t *tx, variant_t *var)
{
    int i;
    for (i=0; i<tx->nexon; i++)
        if ( var->beg <= tx->exon[i].end && var->end >= tx->exon[i].beg ) return i;
    return -1;
}

static int find_intron(gf_tscript_t *tr, tscript_t *tx, variant_t *var, uint32_t *beg, uint32_t *end)
{
    int i;
    for (i=0; i+1<tx->nexon; i++)
    {
        exon_t *a = &tx->exon[i], *b = &tx->exon[i+1];
        *beg = tr->strand==STRAND_FWD ? a->end + 1 : b->end + 1;
        *end = tr->strand==STRAND_FWD ? b->beg - 1 : a->beg - 1;
        if ( *beg > *end ) continue;
        if ( var->beg <= *end && var->end >= *beg ) return i;
    }
    return -1;
}

// Transcript offset of a position, or of the first base of the next exon if the position is
// intronic. Returns -1 if there is no exon downstream
static int exonic_offset(gf_tscript_t *tr, tscript_t *tx, uint32_t pos, int *iexon)
{
    int i, toff = tscript_offset(tr, tx, pos, iexon);
    if ( toff >= 0 ) return toff;
    for (i=0; i<tx->nexon; i++)
        if ( tr->strand==STRAND_FWD ? tx->exon[i].beg > pos : tx->exon[i].end < pos ) break;
    if ( i==tx->nexon ) return -1;
    *iexon = i;
    return tx->exon[i].tbeg;
}

/*
    The LOFTEE-2 distance from the start of the last exon, negative inside it. The last exon of the
    transcript, not the last coding one: an exon junction in the 3' UTR makes a stop upstream of it
    a target of NMD. Like the distance from the start of the CDS, it loses a base for each exon
    boundary crossed, as in LOFTEE, from which LOFTEE-2 took them.
*/
static int dist_last_exon(tscript_t *tx, int toff, int iexon)
{
    int last = tx->nexon - 1, last_beg = tx->exon[last].tbeg;
    if ( iexon >= last ) return last_beg - toff;
    return last_beg - 1 - toff - (last - 1 - iexon);
}

static int cmp_indel(const void *a, const void *b)
{
    return ((const indel_t*)a)->off - ((const indel_t*)b)->off;
}

/*
    The transcript offset of the stop codon a frameshift creates, -1 if unknown. The protein predicted
    by csq ends at the stop, e.g. "60DMGQK*>60DWDSLKG*" or "60DMGQK*>60DW..67" with --brief-predictions.
    The translation goes no further than the end of the CDS, so a protein without the stop means the
    frame reads through into the 3' UTR. The stop is located in the CDS of the haplotype, then moved
    back by the indels upstream of it, each from the first base it shifts in the transcript: the first
    deleted base, which on the reverse strand is the last in the genome, or the base after an
    insertion. A stop codon starting in inserted bases is at the base before them, which for a lone
    insertion puts it at the variant. A haplotype-aware compound can list indels past the stop too.
    A frame that reads through ends with the CDS. csq's protein then ends with the last codon of its
    CDS, which includes the stop codon or not depending on the GFF, so that the end found here falls
    anywhere in the last five bases of the CDS with the stop codon, by the length of the indels. A
    stop codon that starts there ends with the CDS too.
*/
static int frameshift_stop(gf_tscript_t *tr, tscript_t *tx, bcsq_t *bcsq)
{
    char *str = bcsq->aa ? strchr(bcsq->aa,'>') : NULL, *end;
    if ( !str ) return -1;
    int stop = strtol(str+1, &end, 10);
    if ( end==str+1 ) return -1;
    if ( (str = strstr(end,"..")) ) stop = atoi(str+2);
    else stop += strcspn(end,"*");

    // dna_change, e.g. 1480CA>C+1501G>T
    args.nindel = 0;
    str = bcsq->dna;
    int fwd = tr->strand==STRAND_FWD;
    while ( str && *str )
    {
        uint32_t pos = strtoul(str, &end, 10);
        size_t rlen = strcspn(end, ">");
        if ( end==str || end[rlen]!='>' ) break;
        char *alt = end + rlen + 1;
        size_t alen = strcspn(alt, "+");
        int iexon, toff = -1;
        if ( alen!=rlen && rlen && pos )
        {
            // the first base the indel shifts in the transcript: the first deleted, or the one after
            // the inserted bases. The replaced bases are beg..last, 0-based, after the padding base
            int pad = alen && toupper((unsigned char)*end)==toupper((unsigned char)*alt);
            uint32_t beg = pos - 1 + pad, last = pos - 1 + rlen - 1;
            if ( beg <= last ) toff = exonic_offset(tr, tx, fwd ? beg : last, &iexon);
            else toff = exonic_offset(tr, tx, fwd ? pos : pos - 1, &iexon);
        }
        if ( toff >= 0 )
        {
            hts_expand(indel_t, args.nindel+1, args.mindel, args.indel);
            args.indel[args.nindel].off  = toff - 1 - tx->cds_tbeg;
            args.indel[args.nindel].dlen = (int)alen - (int)rlen;
            args.nindel++;
        }
        str = alt + alen;
        if ( *str=='+' ) str++;
    }
    qsort(args.indel, args.nindel, sizeof(*args.indel), cmp_indel);

    // A stop codon starting in inserted bases is at the base before them
    int i, cds_off = 3*(stop - 1);
    for (i=0; i<args.nindel && args.indel[i].off < cds_off; i++)
    {
        indel_t *indel = &args.indel[i];
        cds_off = indel->dlen > 0 && cds_off <= indel->off + indel->dlen ? indel->off : cds_off - indel->dlen;
    }

    int toff = tx->cds_tbeg + cds_off;
    return toff >= tx->cds_tend - 4 ? tx->cds_tend : toff;
}

// The variant and its premature stop codon, -1 if the variant is past the last exon. The stop of a
// frameshift is used when csq gives it; one before the variant is in the inserted bases
static int locate_ptc(gf_tscript_t *tr, tscript_t *tx, variant_t *var, bcsq_t *bcsq, ptc_t *ptc)
{
    ptc->var = exonic_offset(tr, tx, var->pos, &ptc->ivar);
    if ( ptc->var < 0 ) return -1;

    ptc->stop  = ptc->var;
    ptc->istop = ptc->ivar;
    if ( bcsq->type & LOF_FRAMESHIFT )
    {
        int stop = frameshift_stop(tr, tx, bcsq);
        if ( stop > ptc->var ) ptc->stop = stop, ptc->istop = tscript_exon(tx, stop);
    }
    return 0;
}

/*
    The GERP score of the bases a..b (1-based, inclusive, either order) as LOFTEE gets it in
    get_interval_gerp: a one-bin summary from Bio::DB::BigWig, the mean times the length. Jim Kent's
    library makes the summary (bbiSummaryArrayExtended) from the zoom level closest to, but not above,
    half the length, or from the scores if there is none: a zoom record counts in proportion to its
    overlap with the bases, and the scores are clipped to them. The count is then rounded up, with the
    sum scaled to match. Computed in the same order, the result is the same to the last bit.
*/
static double gerp_interval(uint32_t a, uint32_t b)
{
    gerp_t *gerp = args.gerp;
    uint32_t beg = (a < b ? a : b) - 1, end = a < b ? b : a, size = end - beg;

    int i, zoom = 0, desired = size / 2, best = INT_MAX;
    if ( desired > 1 )
        for (i=0; i<gerp->nzoom; i++)
        {
            int diff = desired - gerp->zoom[i];
            if ( diff >= 0 && diff < best ) best = diff, zoom = gerp->zoom[i];
        }

    hts_itr_t *itr = args.gerp_tid < 0 ? NULL : tbx_itr_queryi(gerp->tbx, args.gerp_tid, beg, end);
    int covered = 0;
    double count = 0, sum = 0;
    while ( itr && tbx_itr_next(gerp->fp, gerp->tbx, itr, &gerp->line) >= 0 )
    {
        // chrom, beg, end, level, count, value
        char *str = strchr(gerp->line.s, '\t'), *end_ptr;
        if ( !str ) error("Could not parse %s: %s\n", gerp->fname, gerp->line.s);
        uint32_t rbeg = strtoul(str + 1, &str, 10);
        uint32_t rend = strtoul(str + 1, &str, 10);
        int level = strtol(str + 1, &str, 10);
        uint32_t n = strtoul(str + 1, &end_ptr, 10);
        if ( *str!='\t' || (level >= 0 && *end_ptr!='\t') ) error("Could not parse %s: %s\n", gerp->fname, gerp->line.s);
        str = end_ptr + 1;

        if ( level < 0 )
        {
            if ( rbeg <= beg && rend >= end ) covered = 1;
            continue;
        }
        if ( level!=zoom ) continue;
        if ( zoom )
        {
            // a zoom record: n bases with data, str their sum (bbiSummarySlice)
            int overlap = (rend < end ? rend : end) - (rbeg > beg ? rbeg : beg);
            if ( overlap <= 0 ) continue;
            double factor = (double)overlap / (rend - rbeg);
            count += n * factor;
            sum += strtof(str, NULL) * factor;
            continue;
        }
        // scores of n bases each from rbeg, clipped to the query (bigWigIntervalQuery, bbiIntervalSlice)
        uint32_t ibeg;
        for (ibeg=rbeg; ibeg < rend; ibeg += n)
        {
            float val = strtof(str, &end_ptr);
            if ( end_ptr==str ) error("Could not parse %s: %s\n", gerp->fname, gerp->line.s);
            str = *end_ptr==',' ? end_ptr + 1 : end_ptr;
            uint32_t s = ibeg > beg ? ibeg : beg, e = ibeg + n < end ? ibeg + n : end;
            if ( s >= e ) continue;
            int isize = e - s;
            double factor = (double)isize / isize;
            double weight = isize * factor;
            count += weight;
            sum += val * weight;
        }
    }
    if ( itr ) hts_itr_destroy(itr);
    if ( !covered )
        error("The bases %s:%"PRIu32"-%"PRIu32" are not in the GERP file %s, make it with lof-gerp.py from the GFF given to +lof\n",
            args.chr_gerp, beg+1, end, gerp->fname);
    if ( count <= 0 ) return 0;

    uint32_t nvalid = ceil(count);
    double norm = (double)nvalid / count;
    double sum_norm = sum * norm;
    double mean = sum_norm / nvalid;
    return (double)size * mean;
}

/*
    LOFTEE's end_trunc, after get_gerp_weighted_dist and get_last_exon_coding_length: from the variant
    to the stop codon, the end of the CDS as given in the GFF, through every exon downstream of the
    variant, including the exons of the 3' UTR after the stop codon, the sum of the GERP scores and the
    distance, which loses a base for each exon; then the distance less the coding length of the exon
    with the stop codon must be at most 50 bp, and the GERP score at most -58.
*/
static int loftee_end_trunc(gf_tscript_t *tr, tscript_t *tx, variant_t *var, int iexon)
{
    if ( !args.chr_gerp )
        error("The sequence \"%s\" is not in the GERP file %s\n", bcf_hdr_id2name(args.hdr_in, args.rid), args.gerp->fname);

    int fwd = tr->strand==STRAND_FWD, i;
    int64_t pos  = (int64_t)var->pos + 1;
    int64_t stop = fwd ? (int64_t)tx->gff_end + 1 : (int64_t)tx->gff_beg + 1;
    double gerp_dist = 0;
    int64_t dist = 0;
    for (i=0; i<tx->nexon; i++)
    {
        int64_t beg = (int64_t)tx->exon[i].beg + 1, end = (int64_t)tx->exon[i].end + 1, a, b;
        if ( fwd ? pos > end : pos < beg ) continue;
        int last = fwd ? beg < stop && end >= stop : end > stop && beg <= stop;
        int in_exon = pos >= beg && pos <= end;
        if ( last ) a = in_exon ? pos : (fwd ? beg : end), b = stop;
        else if ( in_exon ) a = pos, b = fwd ? end : beg;
        else a = beg, b = end;
        gerp_dist = gerp_dist + gerp_interval(a, b);
        dist += a > b ? a - b : b - a;
    }

    int64_t last_len = -1000;
    for (i=tx->nexon-1; i>=iexon; i--)
    {
        int64_t beg = (int64_t)tx->exon[i].beg + 1, end = (int64_t)tx->exon[i].end + 1;
        if ( fwd ? beg > stop : end < stop ) continue;
        if ( fwd ? end >= stop : beg <= stop ) { last_len = fwd ? stop - beg : end - stop; break; }
    }
    int64_t from_last = dist - last_len;

    add_info_score("gerp_dist", gerp_dist);
    add_info_int("bp_dist", dist);
    add_info_int("dist_from_last_exon", from_last);
    add_info("50_bp_rule", from_last <= MIN_DIST_LAST_EXON ? "fail" : "pass");
    return from_last <= MIN_DIST_LAST_EXON && gerp_dist <= GERP_END_TRUNC;
}

/*
    Truncations by the LOFTEE-2 distances from the start of the CDS and from the start of the last
    exon. A variant starting in an intron is measured from the first base of the next exon.

    What matters for a frameshift is the stop codon it creates: whether it triggers NMD, and whether
    it is close enough to the start for translation to reinitiate downstream. end_trunc still refers
    to the frameshift itself and stop_end_trunc to the stop: it filters a frameshift outside the
    region of the LOFTEE-2 end_trunc whose stop falls inside it, the same with --gerp, so that a
    frameshift inside the region is left to the end_trunc of LOFTEE. There is no NMD to escape in
    single-exon transcripts, hence no stop_end_trunc there.
*/
static void check_truncation(gf_tscript_t *tr, tscript_t *tx, variant_t *var, ptc_t *ptc, int iexon, int frameshift)
{
    int from_start = ptc->stop - tx->cds_tbeg - (ptc->istop - tx->cds_ibeg);
    int end_trunc, stop_end_trunc = 0;
    int var_to_last = tx->nexon > 1 ? dist_last_exon(tx, ptc->var, ptc->ivar) : 0;

    if ( args.gerp ) end_trunc = loftee_end_trunc(tr, tx, var, iexon);
    else if ( tx->nexon==1 )
    {
        uint32_t tend = tr->strand==STRAND_FWD ? tr->end : tr->beg;
        uint32_t to_end = var->pos > tend ? var->pos - tend : tend - var->pos;
        add_info_int("dist_tscript_end", to_end);
        end_trunc = to_end <= MIN_DIST_TSCRIPT_END;
    }
    else
    {
        add_info_int("dist_last_exon", var_to_last);
        end_trunc = var_to_last <= MIN_DIST_LAST_EXON;
    }
    if ( frameshift && tx->nexon > 1 )
    {
        int stop_to_last = dist_last_exon(tx, ptc->stop, ptc->istop);
        if ( args.gerp ) add_info_int("dist_last_exon", var_to_last);
        add_info_int("stop_dist_last_exon", stop_to_last);
        stop_end_trunc = var_to_last > MIN_DIST_LAST_EXON && stop_to_last <= MIN_DIST_LAST_EXON;
    }
    add_info_int("dist_cds_start", from_start);

    if ( end_trunc ) add_tag("end_trunc", FILTER);
    if ( stop_end_trunc ) add_tag("stop_end_trunc", FILTER);
    if ( from_start <= (tx->nexon==1 ? MIN_DIST_CDS_START_1EX : MIN_DIST_CDS_START) ) add_tag("start_trunc", FILTER);
}

/*
    The NMD region of Blakes et al. of a premature stop codon. Unlike the LOFTEE-2 distances, these
    are plain 1-based distances, as in their code: the first base of the CDS is 1 base from its start
    and the last base of an exon 1 base upstream of its junction. As for end_trunc, distal is the
    last exon of the transcript, coding or not, and the last 50 bases of the exon before it. A
    transcript of one exon is distal past its first coding bases.
*/
static const char *nmd_region(tscript_t *tx, ptc_t *ptc)
{
    exon_t *exon = &tx->exon[ptc->istop];
    int from_start  = ptc->stop - tx->cds_tbeg + 1;
    int to_junction = exon->tbeg + (exon->end - exon->beg) - ptc->stop + 1;
    int last = tx->nexon - 1;

    if ( from_start <= NMD_START_PROXIMAL ) return "start_proximal";
    if ( ptc->istop >= last ) return "distal";
    if ( ptc->istop==last-1 && to_junction <= NMD_PENULTIMATE ) return "distal";
    if ( to_junction > NMD_LONG_EXON ) return "long_exon";
    return "nmd_target";
}

static void check_phylocsf(gf_tscript_t *tr, int iexon)
{
    const char *id = gff_id2string(args.gff, transcript, tr->id);
    args.tmp.l = 0;
    kputsn(id, strcspn(id,"."), &args.tmp);

    int idx;
    phylocsf_t *phylo = khash_str2int_get(args.phylo_idx, args.tmp.s, &idx) < 0 ? NULL : &args.phylo[idx];
    if ( !phylo || iexon >= phylo->nexon || isnan(phylo->orf[iexon]) )
    {
        add_info("phylocsf_too_short", NULL);      // LOFTEE's name for an exon without scores
        return;
    }
    add_info_score("ann_orf", phylo->orf[iexon]);
    add_info_score("max_orf", phylo->max[iexon]);
    if ( phylo->orf[iexon] >= 0 ) return;
    add_tag(phylo->max[iexon] > 0 ? "phylocsf_unlikely_orf" : "phylocsf_weak", FLAG);
}

// The 9 bases around an SNV in an acceptor contain another acceptor in frame
static int is_nagnag(gf_tscript_t *tr, variant_t *var)
{
    char seq[10];
    if ( var->pos < 4 || fetch_seq(args.ref, args.chr_ref, var->pos - 4, var->pos + 4, tr->strand, seq) < 0 ) return 0;
    int i;
    for (i=0; i+4<9; i++)
        if ( seq[i]=='A' && seq[i+1]=='G' && seq[i+3]=='A' && seq[i+4]=='G' ) return 1;
    return 0;
}

static void check_intron(gf_tscript_t *tr, tscript_t *tx, variant_t *var, int csq, uint32_t beg, uint32_t end)
{
    int fwd = tr->strand==STRAND_FWD;
    add_info_int("intron_size", end - beg + 1);
    if ( end - beg + 1 < MIN_INTRON_SIZE ) add_tag("small_intron", FILTER);
    if ( csq & (LOF_DONOR|LOF_ACCEPTOR) )
    {
        char donor[3], acceptor[3];
        if ( fetch_seq(args.ref, args.chr_ref, fwd ? beg : end - 1, fwd ? beg + 1 : end, tr->strand, donor) < 0 ||
             fetch_seq(args.ref, args.chr_ref, fwd ? end - 1 : beg, fwd ? end : beg + 1, tr->strand, acceptor) < 0 )
            error("Failed to fetch the intron %s:%"PRIu32"-%"PRIu32" from the reference\n", args.chr_ref, beg+1, end+1);

        // The alleles on the transcript strand
        char ref = fwd ? var->ref : complement(var->ref);
        char alt = fwd ? var->alt : complement(var->alt);
        if ( csq & LOF_DONOR && var->ref && !strcmp(donor,"GC") && ref=='C' && alt=='T' ) add_tag("gc_to_gt_donor", FILTER);
        if ( strcmp(donor,"GT") || strcmp(acceptor,"AG") ) add_tag("non_can_splice", FLAG);
        if ( fwd ? var->end < tx->cds_beg : var->beg > tx->cds_end ) add_tag("5utr_splice", FILTER);
        if ( fwd ? var->beg > tx->cds_end : var->end < tx->cds_beg ) add_tag("3utr_splice", FILTER);
    }
    if ( csq & LOF_ACCEPTOR && var->ref && is_nagnag(tr, var) ) add_tag("nagnag_site", FLAG);
}

// The ancestral allele is the one of the purported loss of function. SNVs only, as LOFTEE
static void check_ancestral(variant_t *var)
{
    if ( !args.chr_anc ) { args.nno_ancestral++; return; }
    char base[2];
    if ( fetch_seq(args.anc, args.chr_anc, var->pos, var->pos, STRAND_FWD, base) < 0 ) return;
    if ( base[0]==var->alt ) add_tag("anc_allele", FILTER);
}

// The filters and flags in the order LOFTEE runs them
static const char *assess(gf_tscript_t *tr, tscript_t *tx, variant_t *var, bcsq_t *bcsq)
{
    int csq = bcsq->type;
    args.csq_filters.l = args.csq_flags.l = args.csq_info.l = 0;
    args.csq_region = "other";     // a splice site of a coding intron: where it stops depends on the splicing

    if ( csq & (LOF_STOP_GAINED|LOF_FRAMESHIFT) )
    {
        int iexon = find_exon(tx, var);
        ptc_t ptc;
        if ( iexon < 0 ) add_tag("no_exon_number", FLAG);
        else
        {
            if ( locate_ptc(tr, tx, var, bcsq, &ptc)==0 )
            {
                check_truncation(tr, tx, var, &ptc, iexon, csq & LOF_FRAMESHIFT);
                args.csq_region = nmd_region(tx, &ptc);
            }
            if ( tx->nexon==1 ) add_tag("single_exon", FLAG);
            else if ( tx->incomplete ) add_tag("incomplete_cds", FILTER);
            check_phylocsf(tr, iexon);
        }
    }
    else if ( var->end < tx->cds_beg || var->beg > tx->cds_end ) args.csq_region = "non_coding";
    uint32_t beg, end;
    if ( find_intron(tr, tx, var, &beg, &end) >= 0 ) check_intron(tr, tx, var, csq, beg, end);
    if ( var->ref ) check_ancestral(var);

    return args.csq_filters.l ? "LC" : "HC";
}

// The consequence types of a BCSQ entry relevant to LOFTEE, e.g. "frameshift&splice_acceptor|..."
static int parse_csq(const char *str)
{
    int csq = 0;
    while ( *str && *str!='|' )
    {
        size_t len = strcspn(str, "&|");
        if ( len==11 && !strncmp(str,"stop_gained",len) ) csq |= LOF_STOP_GAINED;
        else if ( len==10 && !strncmp(str,"frameshift",len) ) csq |= LOF_FRAMESHIFT;
        else if ( len==12 && !strncmp(str,"splice_donor",len) ) csq |= LOF_DONOR;
        else if ( len==15 && !strncmp(str,"splice_acceptor",len) ) csq |= LOF_ACCEPTOR;
        str += len;
        if ( *str=='&' ) str++;
    }
    return csq;
}

// Split a BCSQ entry in place
static void parse_bcsq(char *str, bcsq_t *bcsq)
{
    char *field[7] = {NULL};
    int i;
    for (i=0; i<7 && str; i++)
    {
        field[i] = str;
        if ( (str = strchr(str,'|')) ) *str++ = 0;
    }
    bcsq->type    = parse_csq(field[0]);
    bcsq->tscript = field[2];
    bcsq->aa      = field[5];
    bcsq->dna     = field[6];
}

/*
    The confidence of one BCSQ entry, NULL if it is not a loss of function. Haplotype-aware csq prints
    a compound consequence at one site only and "@POS" at the others, which are left out, and marks
    with '*' consequences downstream of a stop on the same haplotype, which are assessed as any other
*/
static const char *assess_bcsq(char *str, variant_t *var)
{
    if ( *str=='@' ) return NULL;
    if ( *str=='*' ) str++;

    bcsq_t bcsq;
    parse_bcsq(str, &bcsq);
    if ( !bcsq.type || !bcsq.tscript ) return NULL;

    gf_tscript_t *tr = find_tscript(bcsq.tscript, var);
    if ( !tr ) { args.nunknown_tscript++; return NULL; }
    if ( tr->type!=GF_PROTEIN_CODING ) return NULL;

    tscript_t *tx = tscript_get(tr);
    if ( !tx->ok ) return NULL;
    return assess(tr, tx, var, &bcsq);
}

static int has_lof_csq(const char *bcsq)
{
    return strstr(bcsq,"stop_gained") || strstr(bcsq,"frameshift") || strstr(bcsq,"splice_donor") || strstr(bcsq,"splice_acceptor");
}

int init(int argc, char **argv, bcf_hdr_t *in, bcf_hdr_t *out)
{
    char *ref_fname = NULL, *gff_fname = NULL, *anc_fname = NULL, *phylo_fname = NULL, *gerp_fname = NULL;
    int c, force = 0;

    memset(&args, 0, sizeof(args));
    args.hdr_in  = in;
    args.hdr_out = out;
    args.csq_tag = "BCSQ";
    args.rid     = -1;

    static struct option loptions[] =
    {
        {"ancestral",required_argument,NULL,'a'},
        {"custom-tag",required_argument,NULL,'c'},
        {"fasta-ref",required_argument,NULL,'f'},
        {"force",no_argument,NULL,1},
        {"gff-annot",required_argument,NULL,'g'},
        {"info",no_argument,NULL,2},
        {"phylocsf",required_argument,NULL,'p'},
        {"gerp",required_argument,NULL,3},
        {NULL,0,NULL,0}
    };
    while ((c = getopt_long(argc, argv, "a:c:f:g:p:h?", loptions, NULL)) >= 0)
    {
        switch (c)
        {
            case 'a': anc_fname = optarg; break;
            case 'c': args.csq_tag = optarg; break;
            case 'f': ref_fname = optarg; break;
            case 'g': gff_fname = optarg; break;
            case 'p': phylo_fname = optarg; break;
            case  1 : force = 1; break;
            case  2 : args.write_info = 1; break;
            case  3 : gerp_fname = optarg; break;
            case 'h':
            case '?':
            default: error("%s", usage()); break;
        }
    }
    if ( !ref_fname ) error("Missing the -f option\n");
    if ( !gff_fname ) error("Missing the -g option\n");
    if ( !anc_fname ) error("Missing the -a option\n");
    if ( !phylo_fname ) error("Missing the -p option\n");

    if ( !bcf_hdr_idinfo_exists(in, BCF_HL_INFO, bcf_hdr_id2int(in, BCF_DT_ID, args.csq_tag)) )
        error("The INFO/%s tag is not in the header, run bcftools csq first\n", args.csq_tag);
    const char *tags[] = { "LOF", "LOF_FILTERS", "LOF_FLAGS", "LOF_REGION", "LOF_INFO" };
    for (c=0; c<5; c++)
        if ( bcf_hdr_idinfo_exists(in, BCF_HL_INFO, bcf_hdr_id2int(in, BCF_DT_ID, tags[c])) )
            error("The input has INFO/%s already, remove it with "
                "\"bcftools annotate -x INFO/LOF,INFO/LOF_FILTERS,INFO/LOF_FLAGS,INFO/LOF_REGION,INFO/LOF_INFO\"\n", tags[c]);

    if ( !(args.ref = fai_load(ref_fname)) ) error("Failed to load the fasta index of %s\n", ref_fname);
    if ( !(args.anc = fai_load(anc_fname)) ) error("Failed to load the fasta index of %s\n", anc_fname);
    phylocsf_init(phylo_fname);
    if ( gerp_fname ) gerp_init(gerp_fname);

    args.gff = gff_init(gff_fname);
    gff_set(args.gff, force_out_of_phase, force);
    gff_parse(args.gff);
    args.idx_tscript = gff_get(args.gff, idx_tscript);
    args.idx_exon    = gff_get(args.gff, idx_exon);
    args.itr_tscript = regitr_init(args.idx_tscript);
    args.itr_exon    = regitr_init(args.idx_exon);

    bcf_hdr_printf(out, "##INFO=<ID=LOF,Number=.,Type=String,Description=\"LOFTEE confidence of each %s consequence: "
        "HC high, LC low (LOF_FILTERS set), '.' not a loss of function\">", args.csq_tag);
    bcf_hdr_printf(out, "##INFO=<ID=LOF_FILTERS,Number=.,Type=String,Description=\"LOFTEE filters that make each %s consequence LC, "
        "separated by '&', '.' if none\">", args.csq_tag);
    bcf_hdr_printf(out, "##INFO=<ID=LOF_FLAGS,Number=.,Type=String,Description=\"LOFTEE flags of each %s consequence, informative "
        "only, separated by '&', '.' if none\">", args.csq_tag);
    bcf_hdr_printf(out, "##INFO=<ID=LOF_REGION,Number=.,Type=String,Description=\"NMD region of the premature stop codon of each %s "
        "consequence (Blakes et al. 2026): start_proximal, distal, long_exon or nmd_target; non_coding for a splice site "
        "of a UTR intron, other for a splice site of a coding intron\">", args.csq_tag);
    if ( args.write_info && !args.gerp )
        bcf_hdr_printf(out, "##INFO=<ID=LOF_INFO,Number=.,Type=String,Description=\"Values behind the LOFTEE filters and flags of "
            "each %s consequence, key:value pairs separated by '&', '.' if none: dist_last_exon and stop_dist_last_exon, the "
            "LOFTEE-2 distances of the variant and of the new stop codon of a frameshift from the start of the last exon; "
            "dist_cds_start, of the premature stop codon from the start of the CDS; dist_tscript_end, of the variant from the "
            "end of a single-exon transcript; ann_orf and max_orf, the PhyloCSF scores of the exon, or phylocsf_too_short "
            "if it has none; intron_size\">", args.csq_tag);
    else if ( args.write_info )
        bcf_hdr_printf(out, "##INFO=<ID=LOF_INFO,Number=.,Type=String,Description=\"Values behind the LOFTEE filters and flags of "
            "each %s consequence, key:value pairs separated by '&', '.' if none: gerp_dist, bp_dist, dist_from_last_exon and "
            "50_bp_rule, LOFTEE's GERP-weighted and plain distances from the variant to the stop codon, the latter less the coding "
            "length of the exon with the stop codon, and its 50 bp rule; dist_last_exon and stop_dist_last_exon, the LOFTEE-2 "
            "distances of a frameshift and of its new stop codon from the start of the last exon; dist_cds_start, of the "
            "premature stop codon from the start of the CDS; ann_orf and max_orf, the PhyloCSF scores of the exon, or "
            "phylocsf_too_short if it has none; intron_size\">", args.csq_tag);
    return 0;
}

// Append the value of one consequence to an INFO list
static void push_value(kstring_t *str, int i, const char *value)
{
    if ( i ) kputc(',', str);
    kputs(value ? value : ".", str);
}

bcf1_t *process(bcf1_t *rec)
{
    if ( bcf_get_info_string(args.hdr_in, rec, args.csq_tag, &args.bcsq, &args.mbcsq) <= 0 ) return rec;
    if ( !has_lof_csq(args.bcsq) ) return rec;
    if ( rec->n_allele > 2 ) { args.nmultiallelic++; return rec; }
    if ( rec->n_allele < 2 || rec->d.allele[1][0]=='<' || rec->d.allele[1][0]=='*' ) return rec;

    set_chr(rec->rid);
    if ( !args.chr_ref ) error("The sequence \"%s\" is not in the reference fasta\n", bcf_seqname(args.hdr_in, rec));

    variant_t var;
    variant_init(&var, rec);

    int nlof = 0, i;
    char *bcsq = args.bcsq;
    args.lof.l = args.filters.l = args.flags.l = args.region.l = args.info.l = 0;
    for (i=0; bcsq; i++)
    {
        char *next = strchr(bcsq, ',');
        if ( next ) *next++ = 0;
        const char *lof = assess_bcsq(bcsq, &var);
        if ( lof ) nlof++;
        push_value(&args.lof, i, lof);
        push_value(&args.filters, i, lof && args.csq_filters.l ? args.csq_filters.s : NULL);
        push_value(&args.flags, i, lof && args.csq_flags.l ? args.csq_flags.s : NULL);
        push_value(&args.region, i, lof ? args.csq_region : NULL);
        push_value(&args.info, i, lof && args.csq_info.l ? args.csq_info.s : NULL);
        bcsq = next;
    }
    if ( !nlof ) return rec;

    if ( bcf_update_info_string(args.hdr_out, rec, "LOF", args.lof.s) < 0 ||
         bcf_update_info_string(args.hdr_out, rec, "LOF_FILTERS", args.filters.s) < 0 ||
         bcf_update_info_string(args.hdr_out, rec, "LOF_FLAGS", args.flags.s) < 0 ||
         bcf_update_info_string(args.hdr_out, rec, "LOF_REGION", args.region.s) < 0 ||
         (args.write_info && bcf_update_info_string(args.hdr_out, rec, "LOF_INFO", args.info.s) < 0) )
        error("Failed to update INFO/LOF at %s:%"PRIhts_pos"\n", bcf_seqname(args.hdr_in, rec), rec->pos + 1);
    return rec;
}

void destroy(void)
{
    if ( args.nmultiallelic )
        fprintf(stderr,"Warning: skipped %d multiallelic records, split them with \"bcftools norm -m-\" before running bcftools csq\n", args.nmultiallelic);
    if ( args.nunknown_tscript )
        fprintf(stderr,"Warning: %d loss-of-function consequences were left out, their transcripts are not in the GFF\n", args.nunknown_tscript);
    if ( args.nno_ancestral )
        fprintf(stderr,"Warning: the ancestral allele of %d consequences was not checked, their chromosome is not in the ancestral sequence\n", args.nno_ancestral);

    tscript_destroy();
    regitr_destroy(args.itr_tscript);
    regitr_destroy(args.itr_exon);
    gff_destroy(args.gff);
    fai_destroy(args.ref);
    fai_destroy(args.anc);
    phylocsf_destroy();
    free(args.bcsq);
    free(args.chr_gff_str.s);
    free(args.chr_ref_str.s);
    free(args.chr_anc_str.s);
    free(args.chr_gerp_str.s);
    gerp_destroy();
    free(args.lof.s);
    free(args.filters.s);
    free(args.flags.s);
    free(args.region.s);
    free(args.info.s);
    free(args.csq_filters.s);
    free(args.csq_flags.s);
    free(args.csq_info.s);
    free(args.tmp.s);
    free(args.indel);
}
