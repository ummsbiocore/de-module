$HOSTNAME = ""
params.outdir = 'results'  


if (!params.counts){params.counts = ""} 
if (!params.groups_file){params.groups_file = ""} 
if (!params.compare_file){params.compare_file = ""} 
if (!params.run_DESeq2){params.run_DESeq2 = ""} 
if (!params.run_limmaVoom){params.run_limmaVoom = ""} 
if (!params.run_gsea_DESeq2){params.run_gsea_DESeq2 = ""} 
if (!params.run_gsea_LimmaVoom){params.run_gsea_LimmaVoom = ""} 
// Stage empty file to be used as an optional input where required
ch_empty_file_1 = file("$baseDir/.emptyfiles/NO_FILE_1", hidden:true)
ch_empty_file_2 = file("$baseDir/.emptyfiles/NO_FILE_2", hidden:true)

g_1_0_g_42 = file(params.counts, type: 'any')
g_1_0_g_24 = file(params.counts, type: 'any')
g_2_1_g_42 = params.groups_file && file(params.groups_file, type: 'any').exists() ? file(params.groups_file, type: 'any') : ch_empty_file_1
g_2_1_g_24 = params.groups_file && file(params.groups_file, type: 'any').exists() ? file(params.groups_file, type: 'any') : ch_empty_file_1
g_3_2_g_42 = params.compare_file && file(params.compare_file, type: 'any').exists() ? file(params.compare_file, type: 'any') : ch_empty_file_2
g_3_2_g_24 = params.compare_file && file(params.compare_file, type: 'any').exists() ? file(params.compare_file, type: 'any') : ch_empty_file_2
Channel.value(params.run_DESeq2).set{g_11_3_g_24}
Channel.value(params.run_limmaVoom).set{g_22_3_g_42}
Channel.value(params.run_gsea_DESeq2).set{g_28_2_g_33}
Channel.value(params.run_gsea_LimmaVoom).set{g_31_2_g_41}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 5
    $MEMORY = 30 
}
//* platform
//* platform
//* autofill

process Prepare_DESeq2 {

input:
 path counts
 path groups_file
 path compare_file
 val run_DESeq2

output:
 path "DE_reports"  ,emit:g_24_outputFile00_g_37 
 val "_des"  ,emit:g_24_postfix10_g_33 
 path "DE_reports/outputs/*_all_deseq2_results.tsv"  ,emit:g_24_outputFile21_g_33 

container "${ params.IMAGE_BASE ? "${params.IMAGE_BASE}/de_module:2.1.0" : "quay.io/viascientific/de_module:2.1.0" }"
stageOutMode 'copy'

when:
run_DESeq2 == 'yes'

script:

feature_type = params.Prepare_DESeq2.feature_type

countsFile = ""
listOfFiles = counts.toString().split(" ")
if (listOfFiles.size() > 1){
	countsFile = listOfFiles[0]
	for(item in listOfFiles){
    	if (feature_type.equals('gene') && item.startsWith("gene") && item.toLowerCase().indexOf("tpm") < 0) {
    		countsFile = item
    		break;
    	} else if (feature_type.equals('transcript') && (item.startsWith("isoforms") || item.startsWith("transcript")) && item.toLowerCase().indexOf("tpm") < 0) {
    		countsFile = item
    		break;	
    	}
	}
} else {
	countsFile = counts
}

if (params.genome_build.startsWith("mousetest_")) {
	orgDB = 'org.Mm.eg.db'
} else if (params.genome_build.startsWith("human_")) {
	orgDB = 'org.Hs.eg.db'
} else if (params.genome_build.startsWith("mouse_")) {
	orgDB = 'org.Mm.eg.db'
} else if (params.genome_build.startsWith("rat_")) {
	orgDB = 'org.Rn.eg.db'
} else if (params.genome_build.startsWith("zebrafish_")) {
	orgDB = 'org.Dr.eg.db'
} else if (params.genome_build.startsWith("c_elegans_")) {
	orgDB = 'org.Ce.eg.db'
} else if (params.genome_build.startsWith("d_melanogaster_")) {
	orgDB = 'org.Dm.eg.db'
} else if (params.genome_build.startsWith("s_cerevisiae_")) {
	orgDB = 'org.Sc.sgd.db'
} else if (params.genome_build.startsWith("s_pombe_")) {
	orgDB = 'NA'
} else if (params.genome_build.startsWith("e_coli_")) {
	orgDB = 'org.EcK12.eg.db'
} else if (params.genome_build.startsWith("dog_")) {
	orgDB = 'org.Cf.eg.db'
} else if (params.genome_build == "custom"){
	orgDB = 'NA'
} else {
	orgDB = 'NA'
}

include_distribution = params.Prepare_DESeq2.include_distribution
include_all2all = params.Prepare_DESeq2.include_all2all
include_pca = params.Prepare_DESeq2.include_pca

filter_type = params.Prepare_DESeq2.filter_type
min_count = params.Prepare_DESeq2.min_count
min_samples = params.Prepare_DESeq2.min_samples
min_counts_per_sample = params.Prepare_DESeq2.min_counts_per_sample
excluded_events = params.Prepare_DESeq2.excluded_events

include_batch_correction = params.Prepare_DESeq2.include_batch_correction
batch_correction_column = params.Prepare_DESeq2.batch_correction_column
batch_correction_group_column = params.Prepare_DESeq2.batch_correction_group_column
batch_normalization_algorithm = params.Prepare_DESeq2.batch_normalization_algorithm

transformation = params.Prepare_DESeq2.transformation
pca_color = params.Prepare_DESeq2.pca_color
pca_shape = params.Prepare_DESeq2.pca_shape
pca_fill = params.Prepare_DESeq2.pca_fill
pca_transparency = params.Prepare_DESeq2.pca_transparency
pca_label = params.Prepare_DESeq2.pca_label

include_deseq2 = params.Prepare_DESeq2.include_deseq2
input_mode = params.Prepare_DESeq2.input_mode
design = params.Prepare_DESeq2.design
fitType = params.Prepare_DESeq2.fitType
use_batch_corrected_in_DE = params.Prepare_DESeq2.use_batch_corrected_in_DE
apply_shrinkage = params.Prepare_DESeq2.apply_shrinkage
shrinkage_type = params.Prepare_DESeq2.shrinkage_type
include_volcano = params.Prepare_DESeq2.include_volcano
include_ma = params.Prepare_DESeq2.include_ma
include_heatmap = params.Prepare_DESeq2.include_heatmap

padj_significance_cutoff = params.Prepare_DESeq2.padj_significance_cutoff
fc_significance_cutoff = params.Prepare_DESeq2.fc_significance_cutoff
padj_floor = params.Prepare_DESeq2.padj_floor
fc_ceiling = params.Prepare_DESeq2.fc_ceiling

convert_names = params.Prepare_DESeq2.convert_names
count_file_names = params.Prepare_DESeq2.count_file_names
converted_name = params.Prepare_DESeq2.converted_name
num_labeled = params.Prepare_DESeq2.num_labeled
highlighted_genes = params.Prepare_DESeq2.highlighted_genes
include_volcano_highlighted = params.Prepare_DESeq2.include_volcano_highlighted
include_ma_highlighted = params.Prepare_DESeq2.include_ma_highlighted

//* @style @condition:{convert_names="true", count_file_names, converted_name},{convert_names="false"},{include_batch_correction="true", batch_correction_column, batch_correction_group_column, batch_normalization_algorithm, use_batch_corrected_in_DE},{include_batch_correction="false"},{include_deseq2="true", design, fitType, apply_shrinkage, shrinkage_type, include_volcano, include_ma, include_heatmap, padj_significance_cutoff, fc_significance_cutoff, padj_floor, fc_ceiling, convert_names, count_file_names, converted_name, num_labeled, highlighted_genes},{include_deseq2="false"},{apply_shrinkage="true", shrinkage_type},{apply_shrinkage="false"},{include_pca="true", transformation, pca_color, pca_shape, pca_fill, pca_transparency, pca_label},{include_pca="false"} @multicolumn:{include_distribution, include_all2all, include_pca},{filter_type, min_count, min_samples, min_counts_per_sample},{include_batch_correction, batch_correction_column, batch_correction_group_column, batch_normalization_algorithm},{design, fitType, use_batch_corrected_in_DE, apply_shrinkage, shrinkage_type},{pca_color, pca_shape, pca_fill, pca_transparency, pca_label},{padj_significance_cutoff, fc_significance_cutoff, padj_floor, fc_ceiling},{convert_names, count_file_names, converted_name},{include_volcano, include_ma, include_heatmap}{include_volcano_highlighted,include_ma_highlighted} 

include_distribution = include_distribution == 'true' ? 'TRUE' : 'FALSE'
include_all2all = include_all2all == 'true' ? 'TRUE' : 'FALSE'
include_pca = include_pca == 'true' ? 'TRUE' : 'FALSE'
include_batch_correction = include_batch_correction == 'true' ? 'TRUE' : 'FALSE'
include_deseq2 = include_deseq2 == 'true' ? 'TRUE' : 'FALSE'
use_batch_corrected_in_DE = use_batch_corrected_in_DE  == 'true' ? 'TRUE' : 'FALSE'
apply_shrinkage = apply_shrinkage == 'true' ? 'TRUE' : 'FALSE'
convert_names = convert_names == 'true' ? 'TRUE' : 'FALSE'
include_ma = include_ma == 'true' ? 'TRUE' : 'FALSE'
include_volcano = include_volcano == 'true' ? 'TRUE' : 'FALSE'
include_heatmap = include_heatmap == 'true' ? 'TRUE' : 'FALSE'

excluded_events = excluded_events.replace("\n", " ").replace(',', ' ')

pca_color_arg = pca_color.equals('') ? '' : '--pca-color ' + pca_color
pca_shape_arg = pca_shape.equals('') ? '' : '--pca-shape ' + pca_shape
pca_fill_arg = pca_fill.equals('') ? '' : '--pca-fill ' + pca_fill
pca_transparency_arg = pca_transparency.equals('') ? '' : '--pca-transparency ' + pca_transparency
pca_label_arg = pca_label.equals('') ? '' : '--pca-label ' + pca_label

highlighted_genes = highlighted_genes.replace("\n", " ").replace(',', ' ')

excluded_events_arg = excluded_events.equals('') ? '' : '--excluded-events ' + excluded_events
highlighted_genes_arg = highlighted_genes.equals('') ? '' : '--highlighted-genes ' + highlighted_genes
include_ma_highlighted = include_ma_highlighted == 'true' ? 'TRUE' : 'FALSE'
include_volcano_highlighted = include_volcano_highlighted == 'true' ? 'TRUE' : 'FALSE'

threads = task.cpus

"""
mkdir reports
mkdir inputs
mkdir outputs
cp ${groups_file} inputs/${groups_file}
cp ${compare_file} inputs/${compare_file}
cp ${countsFile} inputs/${countsFile}
cp inputs/${groups_file} inputs/.de_metadata.txt
cp inputs/${compare_file} inputs/.comparisons.tsv

prepare_DESeq2.py \
--counts inputs/${countsFile} --groups inputs/${groups_file} --comparisons inputs/${compare_file} --feature-type ${feature_type} \
--include-distribution ${include_distribution} --include-all2all ${include_all2all} --include-pca ${include_pca} \
--filter-type ${filter_type} --min-counts-per-event ${min_count} --min-samples-per-event ${min_samples} --min-counts-per-sample ${min_counts_per_sample} \
--transformation ${transformation} ${pca_color_arg} ${pca_shape_arg} ${pca_fill_arg} ${pca_transparency_arg} ${pca_label_arg} \
--include-batch-correction ${include_batch_correction} --batch-correction-column ${batch_correction_column} --batch-correction-group-column ${batch_correction_group_column} --batch-normalization-algorithm ${batch_normalization_algorithm} \
--include-DESeq2 ${include_deseq2} --input-mode ${input_mode} --design '${design}' --fitType ${fitType} --use-batch-correction-in-DE ${use_batch_corrected_in_DE} --apply-shrinkage ${apply_shrinkage} --shrinkage-type ${shrinkage_type} \
--include-volcano ${include_volcano} --include-ma ${include_ma} --include-heatmap ${include_heatmap} \
--padj-significance-cutoff ${padj_significance_cutoff} --fc-significance-cutoff ${fc_significance_cutoff} --padj-floor ${padj_floor} --fc-ceiling ${fc_ceiling} \
--convert-names ${convert_names} --count-file-names ${count_file_names} --converted-names ${converted_name} --org-db ${orgDB} --num-labeled ${num_labeled} \
${highlighted_genes_arg} --include-volcano-highlighted ${include_volcano_highlighted} --include-ma-highlighted ${include_ma_highlighted} \
${excluded_events_arg} \
--threads ${task.cpus}

mkdir DE_reports
mv *.Rmd DE_reports
mv *.html DE_reports
mv inputs DE_reports/
mv outputs DE_reports/
"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 5
    $MEMORY = 30 
}
//* platform
//* platform
//* autofill

process Prepare_GSEA_DESeq2 {

input:
 val postfix
 path input
 val run_GSEA

output:
 path "GSEA_reports"  ,emit:g_33_outputFile01_g_37 
 path "GSEA"  ,emit:g_33_outputFile11 

container "${ params.IMAGE_BASE ? "${params.IMAGE_BASE}/gsea_module:2.0.0" : "quay.io/viascientific/gsea_module:2.0.0" }"


// SET second output to "{GSEA,outputs}" when launched apps can reach parent directory

when:
run_GSEA == 'yes'

script:

if (postfix.equals(" ")) {
	postfix = ''
}

event_column = params.Prepare_GSEA_DESeq2.event_column
fold_change_column = params.Prepare_GSEA_DESeq2.fold_change_column

if (params.genome_build.startsWith("human_")) {
	species = 'human'
} else if (params.genome_build.startsWith("mouse_")) {
	species = 'mouse'
} else {
	species = 'NA'
}

local_species = params.Prepare_GSEA_DESeq2.local_species
H = params.Prepare_GSEA_DESeq2.H
C1 = params.Prepare_GSEA_DESeq2.C1
C2 = params.Prepare_GSEA_DESeq2.C2
C2_CGP = params.Prepare_GSEA_DESeq2.C2_CGP
C2_CP = params.Prepare_GSEA_DESeq2.C2_CP
C3_MIR = params.Prepare_GSEA_DESeq2.C3_MIR
C3_TFT = params.Prepare_GSEA_DESeq2.C3_TFT
C4 = params.Prepare_GSEA_DESeq2.C4
C4_CGN = params.Prepare_GSEA_DESeq2.C4_CGN
C4_CM = params.Prepare_GSEA_DESeq2.C4_CM
C5 = params.Prepare_GSEA_DESeq2.C5
C5_GO = params.Prepare_GSEA_DESeq2.C5_GO
C5_GO_BP = params.Prepare_GSEA_DESeq2.C5_GO_BP
C5_GO_CC = params.Prepare_GSEA_DESeq2.C5_GO_CC
C5_GO_MF = params.Prepare_GSEA_DESeq2.C5_GO_MF
C5_HPO = params.Prepare_GSEA_DESeq2.C5_HPO
C6 = params.Prepare_GSEA_DESeq2.C6
C7 = params.Prepare_GSEA_DESeq2.C7
C8 = params.Prepare_GSEA_DESeq2.C8
MH = params.Prepare_GSEA_DESeq2.MH
M1 = params.Prepare_GSEA_DESeq2.M1
M2 = params.Prepare_GSEA_DESeq2.M2
M2_CGP = params.Prepare_GSEA_DESeq2.M2_CGP
M2_CP = params.Prepare_GSEA_DESeq2.M2_CP
M3_GTRD = params.Prepare_GSEA_DESeq2.M3_GTRD
M3_miRDB = params.Prepare_GSEA_DESeq2.M3_miRDB
M5 = params.Prepare_GSEA_DESeq2.M5
M5_GO = params.Prepare_GSEA_DESeq2.M5_GO
M5_GO_BP = params.Prepare_GSEA_DESeq2.M5_GO_BP
M5_GO_CC = params.Prepare_GSEA_DESeq2.M5_GO_CC
M5_GO_MF = params.Prepare_GSEA_DESeq2.M5_GO_MF
M5_MPT = params.Prepare_GSEA_DESeq2.M5_MPT
M8 = params.Prepare_GSEA_DESeq2.M8

minSize = params.Prepare_GSEA_DESeq2.minSize
maxSize = params.Prepare_GSEA_DESeq2.maxSize

nes_significance_cutoff = params.Prepare_GSEA_DESeq2.nes_significance_cutoff
padj_significance_cutoff = params.Prepare_GSEA_DESeq2.padj_significance_cutoff

seed = params.Prepare_GSEA_DESeq2.seed

//* @style @condition:{local_species="human",H,C1,C2,C2_CGP,C2_CP,C3_MIR,C3_TFT,C4,C4_CGN,C4_CM,C5,C5_GO,C5_GO_BP,C5_GO_CC,C5_GO_MF,C5_HPO,C6,C7,C8},{local_species="mouse",MH,M1,M2,M2_CGP,M2_CP,M3_GTRD,M3_miRDB,M5,M5_GO,M5_GO_BP,M5_GO_CC,M5_GO_MF,M5_MPT,M8} @multicolumn:{event_column, fold_change_column}, {gmt_list, minSize, maxSize},{H,C1,C2,C2_CGP}, {C2_CP,C3_MIR,C3_TFT,C4},{C4_CGN,C4_CM, C5,C5_GO},{C5_GO_BP,C5_GO_CC,C5_GO_MF,C5_HPO},{C6,C7,C8},{MH,M1,M2,M2_CGP},{M2_CP,M3_GTRD,M3_miRDB,M5},{M5_GO,M5_GO_BP,M5_GO_CC,M5_GO_MF},{M5_MPT,M8},{nes_significance_cutoff, padj_significance_cutoff}

H        = H        == 'true' && species == 'human' ? ' h.all.v2023.2.Hs.symbols.gmt'    : ''
C1       = C1       == 'true' && species == 'human' ? ' c1.all.v2023.2.Hs.symbols.gmt'   : ''
C2       = C2       == 'true' && species == 'human' ? ' c2.all.v2023.2.Hs.symbols.gmt'   : ''
C2_CGP   = C2_CGP   == 'true' && species == 'human' ? ' c2.cgp.v2023.2.Hs.symbols.gmt'   : ''
C2_CP    = C2_CP    == 'true' && species == 'human' ? ' c2.cp.v2023.2.Hs.symbols.gmt'    : ''
C3_MIR   = C3_MIR   == 'true' && species == 'human' ? ' c3.mir.v2023.2.Hs.symbols.gmt'   : ''
C3_TFT   = C3_TFT   == 'true' && species == 'human' ? ' c3.tft.v2023.2.Hs.symbols.gmt'   : ''
C4       = C4       == 'true' && species == 'human' ? ' c4.all.v2023.2.Hs.symbols.gmt'   : ''
C4_CGN   = C4_CGN   == 'true' && species == 'human' ? ' c4.cgn.v2023.2.Hs.symbols.gmt'   : ''
C4_CM    = C4_CM    == 'true' && species == 'human' ? ' c4.cm.v2023.2.Hs.symbols.gmt'    : ''
C5       = C5       == 'true' && species == 'human' ? ' c5.all.v2023.2.Hs.symbols.gmt'   : ''
C5_GO    = C5_GO    == 'true' && species == 'human' ? ' c5.go.v2023.2.Hs.symbols.gmt'    : ''
C5_GO_BP = C5_GO_BP == 'true' && species == 'human' ? ' c5.go.bp.v2023.2.Hs.symbols.gmt' : ''
C5_GO_CC = C5_GO_CC == 'true' && species == 'human' ? ' c5.go.cc.v2023.2.Hs.symbols.gmt' : ''
C5_GO_MF = C5_GO_MF == 'true' && species == 'human' ? ' c5.go.mf.v2023.2.Hs.symbols.gmt' : ''
C5_HPO   = C5_HPO   == 'true' && species == 'human' ? ' c5.hpo.v2023.2.Hs.symbols.gmt'   : ''
C6       = C6       == 'true' && species == 'human' ? ' c6.all.v2023.2.Hs.symbols.gmt'   : ''
C7       = C7       == 'true' && species == 'human' ? ' c7.all.v2023.2.Hs.symbols.gmt'   : ''
C8       = C8       == 'true' && species == 'human' ? ' c8.all.v2023.2.Hs.symbols.gmt'   : ''
MH       = MH       == 'true' && species == 'mouse' ? ' mh.all.v2023.2.Mm.symbols.gmt'   : ''    
M1       = M1       == 'true' && species == 'mouse' ? ' m1.all.v2023.2.Mm.symbols.gmt'   : ''    
M2       = M2       == 'true' && species == 'mouse' ? ' m2.all.v2023.2.Mm.symbols.gmt'   : ''    
M2_CGP   = M2_CGP   == 'true' && species == 'mouse' ? ' m2.cgp.v2023.2.Mm.symbols.gmt'   : ''
M2_CP    = M2_CP    == 'true' && species == 'mouse' ? ' m2.cp.v2023.2.Mm.symbols.gmt'    : '' 
M3_GTRD  = M3_GTRD  == 'true' && species == 'mouse' ? ' m3.gtrd.v2023.2.Mm.symbols.gmt'  : ''
M3_miRDB = M3_miRDB == 'true' && species == 'mouse' ? ' m3.mirdb.v2023.2.Mm.symbols.gmt' : ''
M5       = M5       == 'true' && species == 'mouse' ? ' m5.all.v2023.2.Mm.symbols.gmt'   : ''    
M5_GO    = M5_GO    == 'true' && species == 'mouse' ? ' m5.go.v2023.2.Mm.symbols.gmt'    : '' 
M5_GO_BP = M5_GO_BP == 'true' && species == 'mouse' ? ' m5.go.bp.v2023.2.Mm.symbols.gmt' : ''
M5_GO_CC = M5_GO_CC == 'true' && species == 'mouse' ? ' m5.go.cc.v2023.2.Mm.symbols.gmt' : ''
M5_GO_MF = M5_GO_MF == 'true' && species == 'mouse' ? ' m5.go.mf.v2023.2.Mm.symbols.gmt' : ''
M5_MPT   = M5_MPT   == 'true' && species == 'mouse' ? ' m5.mpt.v2023.2.Mm.symbols.gmt'   : ''
M8       = M8       == 'true' && species == 'mouse' ? ' m8.all.v2023.2.Mm.symbols.gmt'   : ''

gmt_list = H + C1 + C2 + C2_CGP + C2_CP + C3_MIR + C3_TFT + C4 + C4_CGN + C4_CM + C5 + C5_GO + C5_GO_BP + C5_GO_CC + C5_GO_MF + C5_HPO + C6 + C7 + C8 + MH + M1 + M2 + M2_CGP + M2_CP + M3_GTRD + M3_miRDB + M5 + M5_GO + M5_GO_BP + M5_GO_CC + M5_GO_MF + M5_MPT + M8

if (gmt_list.equals("")){
	gmt_list = 'h.all.v2023.2.Hs.symbols.gmt'
}

"""
prepare_GSEA.py \
--input ${input} --species ${species} --event-column ${event_column} --fold-change-column ${fold_change_column} \
--GMT-key /data/gmt_key.txt --GMT-source /data --GMT-list ${gmt_list} --minSize ${minSize} --maxSize ${maxSize} \
--NES ${nes_significance_cutoff} --pvalue ${padj_significance_cutoff} \
--seed ${seed} --threads ${task.cpus} --postfix '_gsea${postfix}'

cp -R outputs GSEA/

mkdir GSEA_reports
cp -R GSEA GSEA_reports/
"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 4 
}
//* platform
//* platform
//* autofill

process DESeq2_Analysis {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /(.*.Rmd|.*.html|inputs|outputs|GSEA)$/) "DESeq2/$filename"}
input:
 path DE_reports
 path GSEA_reports

output:
 path "{*.Rmd,*.html,inputs,outputs,GSEA}"  ,emit:g_37_outputDir00 

container "${ params.IMAGE_BASE ? "${params.IMAGE_BASE}/de_module:2.1.0" : "quay.io/viascientific/de_module:2.1.0" }"

script:
"""
mv DE_reports/* .

if [ -d "GSEA_reports" ]; then
    mv GSEA_reports/* .
fi
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 5
    $MEMORY = 30 
}
//* platform
//* platform
//* autofill

process Prepare_LimmaVoom {

input:
 path counts
 path groups_file
 path compare_file
 val run_limmaVoom

output:
 path "DE_reports"  ,emit:g_42_outputFile00_g_39 
 val "_lv"  ,emit:g_42_postfix10_g_41 
 path "DE_reports/outputs/*_all_limmaVoom_results.tsv"  ,emit:g_42_outputFile21_g_41 

container "${ params.IMAGE_BASE ? "${params.IMAGE_BASE}/de_module:4.0" : "quay.io/viascientific/de_module:4.0" }"

when:
run_limmaVoom == 'yes'

script:

feature_type = params.Prepare_LimmaVoom.feature_type

countsFile = ""
listOfFiles = counts.toString().split(" ")
if (listOfFiles.size() > 1){
	countsFile = listOfFiles[0]
	for(item in listOfFiles){
    	if (feature_type.equals('gene') && item.startsWith("gene") && item.toLowerCase().indexOf("tpm") < 0) {
    		countsFile = item
    		break;
    	} else if (feature_type.equals('transcript') && (item.startsWith("isoforms") || item.startsWith("transcript")) && item.toLowerCase().indexOf("tpm") < 0) {
    		countsFile = item
    		break;	
    	}
	}
} else {
	countsFile = counts
}

if (params.genome_build.startsWith("mousetest_")) {
	orgDB = 'org.Mm.eg.db'
} else if (params.genome_build.startsWith("human_")) {
	orgDB = 'org.Hs.eg.db'
} else if (params.genome_build.startsWith("mouse_")) {
	orgDB = 'org.Mm.eg.db'
} else if (params.genome_build.startsWith("rat_")) {
	orgDB = 'org.Rn.eg.db'
} else if (params.genome_build.startsWith("zebrafish_")) {
	orgDB = 'org.Dr.eg.db'
} else if (params.genome_build.startsWith("c_elegans_")) {
	orgDB = 'org.Ce.eg.db'
} else if (params.genome_build.startsWith("d_melanogaster_")) {
	orgDB = 'org.Dm.eg.db'
} else if (params.genome_build.startsWith("s_cerevisiae_")) {
	orgDB = 'org.Sc.sgd.db'
} else if (params.genome_build.startsWith("s_pombe_")) {
	orgDB = 'NA'
} else if (params.genome_build.startsWith("e_coli_")) {
	orgDB = 'org.EcK12.eg.db'
} else if (params.genome_build.startsWith("dog_")) {
	orgDB = 'org.Cf.eg.db'
} else if (params.genome_build == "custom"){
	orgDB = 'NA'
} else {
	orgDB = 'NA'
}

include_distribution = params.Prepare_LimmaVoom.include_distribution
include_all2all = params.Prepare_LimmaVoom.include_all2all
include_pca = params.Prepare_LimmaVoom.include_pca

filter_type = params.Prepare_LimmaVoom.filter_type
min_count = params.Prepare_LimmaVoom.min_count
min_samples = params.Prepare_LimmaVoom.min_samples
min_counts_per_sample = params.Prepare_LimmaVoom.min_counts_per_sample
excluded_events = params.Prepare_LimmaVoom.excluded_events

include_batch_correction = params.Prepare_LimmaVoom.include_batch_correction
batch_correction_column = params.Prepare_LimmaVoom.batch_correction_column
batch_correction_group_column = params.Prepare_LimmaVoom.batch_correction_group_column
batch_normalization_algorithm = params.Prepare_LimmaVoom.batch_normalization_algorithm

transformation = params.Prepare_LimmaVoom.transformation
pca_color = params.Prepare_LimmaVoom.pca_color
pca_shape = params.Prepare_LimmaVoom.pca_shape
pca_fill = params.Prepare_LimmaVoom.pca_fill
pca_transparency = params.Prepare_LimmaVoom.pca_transparency
pca_label = params.Prepare_LimmaVoom.pca_label

include_limma = params.Prepare_LimmaVoom.include_limma
use_batch_corrected_in_DE = params.Prepare_LimmaVoom.use_batch_corrected_in_DE
normalization_method = params.Prepare_LimmaVoom.normalization_method
logratioTrim = params.Prepare_LimmaVoom.logratioTrim
sumTrim = params.Prepare_LimmaVoom.sumTrim
Acutoff = params.Prepare_LimmaVoom.Acutoff
doWeighting = params.Prepare_LimmaVoom.doWeighting
p = params.Prepare_LimmaVoom.p
include_volcano = params.Prepare_LimmaVoom.include_volcano
include_ma = params.Prepare_LimmaVoom.include_ma
include_heatmap = params.Prepare_LimmaVoom.include_heatmap

padj_significance_cutoff = params.Prepare_LimmaVoom.padj_significance_cutoff
fc_significance_cutoff = params.Prepare_LimmaVoom.fc_significance_cutoff
padj_floor = params.Prepare_LimmaVoom.padj_floor
fc_ceiling = params.Prepare_LimmaVoom.fc_ceiling

convert_names = params.Prepare_LimmaVoom.convert_names
count_file_names = params.Prepare_LimmaVoom.count_file_names
converted_name = params.Prepare_LimmaVoom.converted_name
num_labeled = params.Prepare_LimmaVoom.num_labeled
highlighted_genes = params.Prepare_LimmaVoom.highlighted_genes
include_volcano_highlighted = params.Prepare_LimmaVoom.include_volcano_highlighted
include_ma_highlighted = params.Prepare_LimmaVoom.include_ma_highlighted

//* @style @condition:{convert_names="true", count_file_names, converted_name},{convert_names="false"},{include_batch_correction="true", batch_correction_column, batch_correction_group_column, batch_normalization_algorithm,use_batch_corrected_in_DE},{include_batch_correction="false"},{include_limma="true", normalization_method, logratioTrim, sumTrim, doWeighting, Acutoff, include_volcano, include_ma, include_heatmap, padj_significance_cutoff, fc_significance_cutoff, padj_floor, fc_ceiling, convert_names, count_file_names, converted_name, num_labeled, highlighted_genes},{include_limma="false"},{normalization_method="TMM", logratioTrim, sumTrim, doWeighting, Acutoff},{normalization_method="TMMwsp", logratioTrim, sumTrim, doWeighting, Acutoff},{normalization_method="RLE"},{normalization_method="upperquartile", p},{normalization_method="none"},{include_pca="true", transformation, pca_color, pca_shape, pca_fill, pca_transparency, pca_label},{include_pca="false"} @multicolumn:{include_distribution, include_all2all, include_pca},{filter_type, min_count, min_samples,min_counts_per_sample},{include_batch_correction, batch_correction_column, batch_correction_group_column, batch_normalization_algorithm},{pca_color, pca_shape, pca_fill, pca_transparency, pca_label},{include_limma, use_batch_corrected_in_DE},{normalization_method,logratioTrim,sumTrim,doWeighting,Acutoff,p},{padj_significance_cutoff, fc_significance_cutoff, padj_floor, fc_ceiling},{convert_names, count_file_names, converted_name},{include_volcano, include_ma, include_heatmap}{include_volcano_highlighted,include_ma_highlighted} 

include_distribution = include_distribution == 'true' ? 'TRUE' : 'FALSE'
include_all2all = include_all2all == 'true' ? 'TRUE' : 'FALSE'
include_pca = include_pca == 'true' ? 'TRUE' : 'FALSE'
include_batch_correction = include_batch_correction == 'true' ? 'TRUE' : 'FALSE'
include_limma = include_limma == 'true' ? 'TRUE' : 'FALSE'
use_batch_corrected_in_DE = use_batch_corrected_in_DE  == 'true' ? 'TRUE' : 'FALSE'
convert_names = convert_names == 'true' ? 'TRUE' : 'FALSE'
include_ma = include_ma == 'true' ? 'TRUE' : 'FALSE'
include_volcano = include_volcano == 'true' ? 'TRUE' : 'FALSE'
include_heatmap = include_heatmap == 'true' ? 'TRUE' : 'FALSE'

doWeighting = doWeighting == 'true' ? 'TRUE' : 'FALSE'
TMM_args = normalization_method.equals('TMM') || normalization_method.equals('TMMwsp') ? '--logratio-trim ' + logratioTrim + ' --sum-trim ' + sumTrim + ' --do-weighting ' + doWeighting + ' --A-cutoff="' + Acutoff + '"' : ''
upperquartile_args = normalization_method.equals('upperquartile') ? '--p ' + p : ''

excluded_events = excluded_events.replace("\n", " ").replace(',', ' ')

pca_color_arg = pca_color.equals('') ? '' : '--pca-color ' + pca_color
pca_shape_arg = pca_shape.equals('') ? '' : '--pca-shape ' + pca_shape
pca_fill_arg = pca_fill.equals('') ? '' : '--pca-fill ' + pca_fill
pca_transparency_arg = pca_transparency.equals('') ? '' : '--pca-transparency ' + pca_transparency
pca_label_arg = pca_label.equals('') ? '' : '--pca-label ' + pca_label

highlighted_genes = highlighted_genes.replace("\n", " ").replace(',', ' ')

excluded_events_arg = excluded_events.equals('') ? '' : '--excluded-events ' + excluded_events
highlighted_genes_arg = highlighted_genes.equals('') ? '' : '--highlighted-genes ' + highlighted_genes
include_ma_highlighted = include_ma_highlighted == 'true' ? 'TRUE' : 'FALSE'
include_volcano_highlighted = include_volcano_highlighted == 'true' ? 'TRUE' : 'FALSE'

threads = task.cpus

"""
mkdir inputs
mkdir outputs
cp ${groups_file} inputs/${groups_file}
cp ${compare_file} inputs/${compare_file}
cp ${countsFile} inputs/${countsFile}
cp inputs/${groups_file} inputs/.de_metadata.txt
cp inputs/${compare_file} inputs/.comparisons.tsv

prepare_limmaVoom.py \
--counts inputs/${countsFile} --groups inputs/${groups_file} --comparisons inputs/${compare_file} --feature-type ${feature_type} \
--include-distribution ${include_distribution} --include-all2all ${include_all2all} --include-pca ${include_pca} \
--filter-type ${filter_type} --min-counts-per-event ${min_count} --min-samples-per-event ${min_samples} --min-counts-per-sample ${min_counts_per_sample} \
--transformation ${transformation} ${pca_color_arg} ${pca_shape_arg} ${pca_fill_arg} ${pca_transparency_arg} ${pca_label_arg} \
--include-batch-correction ${include_batch_correction} --batch-correction-column ${batch_correction_column} --batch-correction-group-column ${batch_correction_group_column} --batch-normalization-algorithm ${batch_normalization_algorithm} \
--include-limma ${include_limma} \
--use-batch-correction-in-DE ${use_batch_corrected_in_DE} --normalization-method ${normalization_method} ${TMM_args} ${upperquartile_args} \
--include-volcano ${include_volcano} --include-ma ${include_ma} --include-heatmap ${include_heatmap} \
--padj-significance-cutoff ${padj_significance_cutoff} --fc-significance-cutoff ${fc_significance_cutoff} --padj-floor ${padj_floor} --fc-ceiling ${fc_ceiling} \
--convert-names ${convert_names} --count-file-names ${count_file_names} --org-db ${orgDB} --converted-names ${converted_name} --num-labeled ${num_labeled} \
${highlighted_genes_arg} --include-volcano-highlighted ${include_volcano_highlighted} --include-ma-highlighted ${include_ma_highlighted} \
${excluded_events_arg} \
--threads ${threads}

mkdir DE_reports
mv *.Rmd DE_reports
mv *.html DE_reports
mv inputs DE_reports/
mv outputs DE_reports/
"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 5
    $MEMORY = 30 
}
//* platform
//* platform
//* autofill

process Prepare_GSEA_LimmaVoom {

input:
 val postfix
 path input
 val run_GSEA

output:
 path "GSEA_reports"  ,emit:g_41_outputFile01_g_39 
 path "GSEA"  ,emit:g_41_outputFile11 

container "${ params.IMAGE_BASE ? "${params.IMAGE_BASE}/gsea_module:2.0.0" : "quay.io/viascientific/gsea_module:2.0.0" }"


// SET second output to "{GSEA,outputs}" when launched apps can reach parent directory

when:
run_GSEA == 'yes'

script:

if (postfix.equals(" ")) {
	postfix = ''
}

event_column = params.Prepare_GSEA_LimmaVoom.event_column
fold_change_column = params.Prepare_GSEA_LimmaVoom.fold_change_column

if (params.genome_build.startsWith("human_")) {
	species = 'human'
} else if (params.genome_build.startsWith("mouse_")) {
	species = 'mouse'
} else {
	species = 'NA'
}

local_species = params.Prepare_GSEA_LimmaVoom.local_species
H = params.Prepare_GSEA_LimmaVoom.H
C1 = params.Prepare_GSEA_LimmaVoom.C1
C2 = params.Prepare_GSEA_LimmaVoom.C2
C2_CGP = params.Prepare_GSEA_LimmaVoom.C2_CGP
C2_CP = params.Prepare_GSEA_LimmaVoom.C2_CP
C3_MIR = params.Prepare_GSEA_LimmaVoom.C3_MIR
C3_TFT = params.Prepare_GSEA_LimmaVoom.C3_TFT
C4 = params.Prepare_GSEA_LimmaVoom.C4
C4_CGN = params.Prepare_GSEA_LimmaVoom.C4_CGN
C4_CM = params.Prepare_GSEA_LimmaVoom.C4_CM
C5 = params.Prepare_GSEA_LimmaVoom.C5
C5_GO = params.Prepare_GSEA_LimmaVoom.C5_GO
C5_GO_BP = params.Prepare_GSEA_LimmaVoom.C5_GO_BP
C5_GO_CC = params.Prepare_GSEA_LimmaVoom.C5_GO_CC
C5_GO_MF = params.Prepare_GSEA_LimmaVoom.C5_GO_MF
C5_HPO = params.Prepare_GSEA_LimmaVoom.C5_HPO
C6 = params.Prepare_GSEA_LimmaVoom.C6
C7 = params.Prepare_GSEA_LimmaVoom.C7
C8 = params.Prepare_GSEA_LimmaVoom.C8
MH = params.Prepare_GSEA_LimmaVoom.MH
M1 = params.Prepare_GSEA_LimmaVoom.M1
M2 = params.Prepare_GSEA_LimmaVoom.M2
M2_CGP = params.Prepare_GSEA_LimmaVoom.M2_CGP
M2_CP = params.Prepare_GSEA_LimmaVoom.M2_CP
M3_GTRD = params.Prepare_GSEA_LimmaVoom.M3_GTRD
M3_miRDB = params.Prepare_GSEA_LimmaVoom.M3_miRDB
M5 = params.Prepare_GSEA_LimmaVoom.M5
M5_GO = params.Prepare_GSEA_LimmaVoom.M5_GO
M5_GO_BP = params.Prepare_GSEA_LimmaVoom.M5_GO_BP
M5_GO_CC = params.Prepare_GSEA_LimmaVoom.M5_GO_CC
M5_GO_MF = params.Prepare_GSEA_LimmaVoom.M5_GO_MF
M5_MPT = params.Prepare_GSEA_LimmaVoom.M5_MPT
M8 = params.Prepare_GSEA_LimmaVoom.M8

minSize = params.Prepare_GSEA_LimmaVoom.minSize
maxSize = params.Prepare_GSEA_LimmaVoom.maxSize

nes_significance_cutoff = params.Prepare_GSEA_LimmaVoom.nes_significance_cutoff
padj_significance_cutoff = params.Prepare_GSEA_LimmaVoom.padj_significance_cutoff

seed = params.Prepare_GSEA_LimmaVoom.seed

//* @style @condition:{local_species="human",H,C1,C2,C2_CGP,C2_CP,C3_MIR,C3_TFT,C4,C4_CGN,C4_CM,C5,C5_GO,C5_GO_BP,C5_GO_CC,C5_GO_MF,C5_HPO,C6,C7,C8},{local_species="mouse",MH,M1,M2,M2_CGP,M2_CP,M3_GTRD,M3_miRDB,M5,M5_GO,M5_GO_BP,M5_GO_CC,M5_GO_MF,M5_MPT,M8} @multicolumn:{event_column, fold_change_column}, {gmt_list, minSize, maxSize},{H,C1,C2,C2_CGP}, {C2_CP,C3_MIR,C3_TFT,C4},{C4_CGN,C4_CM, C5,C5_GO},{C5_GO_BP,C5_GO_CC,C5_GO_MF,C5_HPO},{C6,C7,C8},{MH,M1,M2,M2_CGP},{M2_CP,M3_GTRD,M3_miRDB,M5},{M5_GO,M5_GO_BP,M5_GO_CC,M5_GO_MF},{M5_MPT,M8},{nes_significance_cutoff, padj_significance_cutoff}

H        = H        == 'true' && species == 'human' ? ' h.all.v2023.2.Hs.symbols.gmt'    : ''
C1       = C1       == 'true' && species == 'human' ? ' c1.all.v2023.2.Hs.symbols.gmt'   : ''
C2       = C2       == 'true' && species == 'human' ? ' c2.all.v2023.2.Hs.symbols.gmt'   : ''
C2_CGP   = C2_CGP   == 'true' && species == 'human' ? ' c2.cgp.v2023.2.Hs.symbols.gmt'   : ''
C2_CP    = C2_CP    == 'true' && species == 'human' ? ' c2.cp.v2023.2.Hs.symbols.gmt'    : ''
C3_MIR   = C3_MIR   == 'true' && species == 'human' ? ' c3.mir.v2023.2.Hs.symbols.gmt'   : ''
C3_TFT   = C3_TFT   == 'true' && species == 'human' ? ' c3.tft.v2023.2.Hs.symbols.gmt'   : ''
C4       = C4       == 'true' && species == 'human' ? ' c4.all.v2023.2.Hs.symbols.gmt'   : ''
C4_CGN   = C4_CGN   == 'true' && species == 'human' ? ' c4.cgn.v2023.2.Hs.symbols.gmt'   : ''
C4_CM    = C4_CM    == 'true' && species == 'human' ? ' c4.cm.v2023.2.Hs.symbols.gmt'    : ''
C5       = C5       == 'true' && species == 'human' ? ' c5.all.v2023.2.Hs.symbols.gmt'   : ''
C5_GO    = C5_GO    == 'true' && species == 'human' ? ' c5.go.v2023.2.Hs.symbols.gmt'    : ''
C5_GO_BP = C5_GO_BP == 'true' && species == 'human' ? ' c5.go.bp.v2023.2.Hs.symbols.gmt' : ''
C5_GO_CC = C5_GO_CC == 'true' && species == 'human' ? ' c5.go.cc.v2023.2.Hs.symbols.gmt' : ''
C5_GO_MF = C5_GO_MF == 'true' && species == 'human' ? ' c5.go.mf.v2023.2.Hs.symbols.gmt' : ''
C5_HPO   = C5_HPO   == 'true' && species == 'human' ? ' c5.hpo.v2023.2.Hs.symbols.gmt'   : ''
C6       = C6       == 'true' && species == 'human' ? ' c6.all.v2023.2.Hs.symbols.gmt'   : ''
C7       = C7       == 'true' && species == 'human' ? ' c7.all.v2023.2.Hs.symbols.gmt'   : ''
C8       = C8       == 'true' && species == 'human' ? ' c8.all.v2023.2.Hs.symbols.gmt'   : ''
MH       = MH       == 'true' && species == 'mouse' ? ' mh.all.v2023.2.Mm.symbols.gmt'   : ''    
M1       = M1       == 'true' && species == 'mouse' ? ' m1.all.v2023.2.Mm.symbols.gmt'   : ''    
M2       = M2       == 'true' && species == 'mouse' ? ' m2.all.v2023.2.Mm.symbols.gmt'   : ''    
M2_CGP   = M2_CGP   == 'true' && species == 'mouse' ? ' m2.cgp.v2023.2.Mm.symbols.gmt'   : ''
M2_CP    = M2_CP    == 'true' && species == 'mouse' ? ' m2.cp.v2023.2.Mm.symbols.gmt'    : '' 
M3_GTRD  = M3_GTRD  == 'true' && species == 'mouse' ? ' m3.gtrd.v2023.2.Mm.symbols.gmt'  : ''
M3_miRDB = M3_miRDB == 'true' && species == 'mouse' ? ' m3.mirdb.v2023.2.Mm.symbols.gmt' : ''
M5       = M5       == 'true' && species == 'mouse' ? ' m5.all.v2023.2.Mm.symbols.gmt'   : ''    
M5_GO    = M5_GO    == 'true' && species == 'mouse' ? ' m5.go.v2023.2.Mm.symbols.gmt'    : '' 
M5_GO_BP = M5_GO_BP == 'true' && species == 'mouse' ? ' m5.go.bp.v2023.2.Mm.symbols.gmt' : ''
M5_GO_CC = M5_GO_CC == 'true' && species == 'mouse' ? ' m5.go.cc.v2023.2.Mm.symbols.gmt' : ''
M5_GO_MF = M5_GO_MF == 'true' && species == 'mouse' ? ' m5.go.mf.v2023.2.Mm.symbols.gmt' : ''
M5_MPT   = M5_MPT   == 'true' && species == 'mouse' ? ' m5.mpt.v2023.2.Mm.symbols.gmt'   : ''
M8       = M8       == 'true' && species == 'mouse' ? ' m8.all.v2023.2.Mm.symbols.gmt'   : ''

gmt_list = H + C1 + C2 + C2_CGP + C2_CP + C3_MIR + C3_TFT + C4 + C4_CGN + C4_CM + C5 + C5_GO + C5_GO_BP + C5_GO_CC + C5_GO_MF + C5_HPO + C6 + C7 + C8 + MH + M1 + M2 + M2_CGP + M2_CP + M3_GTRD + M3_miRDB + M5 + M5_GO + M5_GO_BP + M5_GO_CC + M5_GO_MF + M5_MPT + M8

if (gmt_list.equals("")){
	gmt_list = 'h.all.v2023.2.Hs.symbols.gmt'
}

"""
prepare_GSEA.py \
--input ${input} --species ${species} --event-column ${event_column} --fold-change-column ${fold_change_column} \
--GMT-key /data/gmt_key.txt --GMT-source /data --GMT-list ${gmt_list} --minSize ${minSize} --maxSize ${maxSize} \
--NES ${nes_significance_cutoff} --pvalue ${padj_significance_cutoff} \
--seed ${seed} --threads ${task.cpus} --postfix '_gsea${postfix}'

cp -R outputs GSEA/

mkdir GSEA_reports
cp -R GSEA GSEA_reports/
"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 4 
}
//* platform
//* platform
//* autofill

process LimmaVoom_Analysis {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /(.*.Rmd|.*.html|inputs|outputs|GSEA)$/) "LimmaVoom/$filename"}
input:
 path DE_reports
 path GSEA_reports

output:
 path "{*.Rmd,*.html,inputs,outputs,GSEA}"  ,emit:g_39_outputDir00 

container "${ params.IMAGE_BASE ? "${params.IMAGE_BASE}/de_module:2.1.0" : "quay.io/viascientific/de_module:2.1.0" }"

script:
"""
mv DE_reports/* .

if [ -d "GSEA_reports" ]; then
    mv GSEA_reports/* .
fi
"""
}


workflow {



Prepare_DESeq2(g_1_0_g_24,g_2_1_g_24,g_3_2_g_24,g_11_3_g_24)
g_24_outputFile00_g_37 = Prepare_DESeq2.out.g_24_outputFile00_g_37
g_24_postfix10_g_33 = Prepare_DESeq2.out.g_24_postfix10_g_33
g_24_outputFile21_g_33 = Prepare_DESeq2.out.g_24_outputFile21_g_33

g_24_postfix10_g_33= g_24_postfix10_g_33.ifEmpty("") 


Prepare_GSEA_DESeq2(g_24_postfix10_g_33,g_24_outputFile21_g_33,g_28_2_g_33)
g_33_outputFile01_g_37 = Prepare_GSEA_DESeq2.out.g_33_outputFile01_g_37
g_33_outputFile11 = Prepare_GSEA_DESeq2.out.g_33_outputFile11

g_33_outputFile01_g_37= g_33_outputFile01_g_37.ifEmpty(ch_empty_file_1) 


DESeq2_Analysis(g_24_outputFile00_g_37,g_33_outputFile01_g_37)
g_37_outputDir00 = DESeq2_Analysis.out.g_37_outputDir00



Prepare_LimmaVoom(g_1_0_g_42,g_2_1_g_42,g_3_2_g_42,g_22_3_g_42)
g_42_outputFile00_g_39 = Prepare_LimmaVoom.out.g_42_outputFile00_g_39
g_42_postfix10_g_41 = Prepare_LimmaVoom.out.g_42_postfix10_g_41
g_42_outputFile21_g_41 = Prepare_LimmaVoom.out.g_42_outputFile21_g_41

g_42_postfix10_g_41= g_42_postfix10_g_41.ifEmpty("") 


Prepare_GSEA_LimmaVoom(g_42_postfix10_g_41,g_42_outputFile21_g_41,g_31_2_g_41)
g_41_outputFile01_g_39 = Prepare_GSEA_LimmaVoom.out.g_41_outputFile01_g_39
g_41_outputFile11 = Prepare_GSEA_LimmaVoom.out.g_41_outputFile11

g_41_outputFile01_g_39= g_41_outputFile01_g_39.ifEmpty(ch_empty_file_1) 


LimmaVoom_Analysis(g_42_outputFile00_g_39,g_41_outputFile01_g_39)
g_39_outputDir00 = LimmaVoom_Analysis.out.g_39_outputDir00


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
