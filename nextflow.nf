$HOSTNAME = ""
params.outdir = 'results'  


if (!params.counts){params.counts = ""} 
if (!params.groups_file){params.groups_file = ""} 
if (!params.compare_file){params.compare_file = ""} 
if (!params.run_DESeq2){params.run_DESeq2 = ""} 
if (!params.run_limmaVoom){params.run_limmaVoom = ""} 
// Stage empty file to be used as an optional input where required
ch_empty_file_1 = file("$baseDir/.emptyfiles/NO_FILE_1", hidden:true)
ch_empty_file_2 = file("$baseDir/.emptyfiles/NO_FILE_2", hidden:true)

g_1_0_g_24 = file(params.counts, type: 'any')
g_1_0_g_25 = file(params.counts, type: 'any')
g_2_1_g_24 = params.groups_file && file(params.groups_file, type: 'any').exists() ? file(params.groups_file, type: 'any') : ch_empty_file_1
g_2_1_g_25 = params.groups_file && file(params.groups_file, type: 'any').exists() ? file(params.groups_file, type: 'any') : ch_empty_file_1
g_3_2_g_24 = params.compare_file && file(params.compare_file, type: 'any').exists() ? file(params.compare_file, type: 'any') : ch_empty_file_2
g_3_2_g_25 = params.compare_file && file(params.compare_file, type: 'any').exists() ? file(params.compare_file, type: 'any') : ch_empty_file_2
Channel.value(params.run_DESeq2).set{g_11_3_g_24}
Channel.value(params.run_limmaVoom).set{g_22_3_g_25}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 5
    $MEMORY = 30 
}
//* platform
//* platform
//* autofill

process Prepare_DESeq2 {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /(.*.html|.*.Rmd|inputs|outputs)$/) "DESeq2/$filename"}
input:
 path counts
 path groups_file
 path compare_file
 val run_DESeq2

output:
 path "{*.html,*.Rmd,inputs,outputs}"  ,emit:g_24_rMarkdown00 

container 'quay.io/viascientific/de_module:4.0'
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
org_db = params.Prepare_DESeq2.org_db
num_labeled = params.Prepare_DESeq2.num_labeled
highlighted_genes = params.Prepare_DESeq2.highlighted_genes
include_volcano_highlighted = params.Prepare_DESeq2.include_volcano_highlighted
include_ma_highlighted = params.Prepare_DESeq2.include_ma_highlighted

//* @style @condition:{convert_names="true", count_file_names, converted_name, org_db},{convert_names="false"},{include_batch_correction="true", batch_correction_column, batch_correction_group_column, batch_normalization_algorithm, use_batch_corrected_in_DE},{include_batch_correction="false"},{include_deseq2="true", design, fitType, apply_shrinkage, shrinkage_type, include_volcano, include_ma, include_heatmap, padj_significance_cutoff, fc_significance_cutoff, padj_floor, fc_ceiling, convert_names, count_file_names, converted_name, org_db, num_labeled, highlighted_genes},{include_deseq2="false"},{apply_shrinkage="true", shrinkage_type},{apply_shrinkage="false"},{include_pca="true", transformation, pca_color, pca_shape, pca_fill, pca_transparency, pca_label},{include_pca="false"} @multicolumn:{include_distribution, include_all2all, include_pca},{filter_type, min_count, min_samples, min_counts_per_sample},{include_batch_correction, batch_correction_column, batch_correction_group_column, batch_normalization_algorithm},{design, fitType, use_batch_corrected_in_DE, apply_shrinkage, shrinkage_type},{pca_color, pca_shape, pca_fill, pca_transparency, pca_label},{padj_significance_cutoff, fc_significance_cutoff, padj_floor, fc_ceiling},{convert_names, count_file_names, converted_name, org_db},{include_volcano, include_ma, include_heatmap}{include_volcano_highlighted,include_ma_highlighted} 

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
mkdir inputs
mkdir outputs
cp ${groups_file} inputs/${groups_file}
cp ${compare_file} inputs/${compare_file}
cp ${countsFile} inputs/${countsFile}
cp inputs/${groups_file} inputs/debrowser_metadata.txt

prepare_DESeq2.py \
--counts inputs/${countsFile} --groups inputs/${groups_file} --comparisons inputs/${compare_file} --feature-type ${feature_type} \
--include-distribution ${include_distribution} --include-all2all ${include_all2all} --include-pca ${include_pca} \
--filter-type ${filter_type} --min-counts-per-event ${min_count} --min-samples-per-event ${min_samples} --min-counts-per-sample ${min_counts_per_sample} \
--transformation ${transformation} ${pca_color_arg} ${pca_shape_arg} ${pca_fill_arg} ${pca_transparency_arg} ${pca_label_arg} \
--include-batch-correction ${include_batch_correction} --batch-correction-column ${batch_correction_column} --batch-correction-group-column ${batch_correction_group_column} --batch-normalization-algorithm ${batch_normalization_algorithm} \
--include-DESeq2 ${include_deseq2} --design '${design}' --fitType ${fitType} --use-batch-correction-in-DE ${use_batch_corrected_in_DE} --apply-shrinkage ${apply_shrinkage} --shrinkage-type ${shrinkage_type} \
--include-volcano ${include_volcano} --include-ma ${include_ma} --include-heatmap ${include_heatmap} \
--padj-significance-cutoff ${padj_significance_cutoff} --fc-significance-cutoff ${fc_significance_cutoff} --padj-floor ${padj_floor} --fc-ceiling ${fc_ceiling} \
--convert-names ${convert_names} --count-file-names ${count_file_names} --converted-names ${converted_name} --org-db ${org_db} --num-labeled ${num_labeled} \
${highlighted_genes_arg} --include-volcano-highlighted ${include_volcano_highlighted} --include-ma-highlighted ${include_ma_highlighted} \
${excluded_events_arg} \
--threads ${threads}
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

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /(.*.html|.*.Rmd|inputs|outputs)$/) "LimmaVoom/$filename"}
input:
 path counts
 path groups_file
 path compare_file
 val run_limmaVoom

output:
 path "{*.html,*.Rmd,inputs,outputs}"  ,emit:g_25_rMarkdown00 

container 'quay.io/viascientific/de_module:4.0'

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
cp inputs/${groups_file} inputs/debrowser_metadata.txt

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
--convert-names ${convert_names} --count-file-names ${count_file_names} --converted-names ${converted_name} --num-labeled ${num_labeled} \
${highlighted_genes_arg} --include-volcano-highlighted ${include_volcano_highlighted} --include-ma-highlighted ${include_ma_highlighted} \
${excluded_events_arg} \
--threads ${threads}
"""

}


workflow {



Prepare_DESeq2(g_1_0_g_24,g_2_1_g_24,g_3_2_g_24,g_11_3_g_24)
g_24_rMarkdown00 = Prepare_DESeq2.out.g_24_rMarkdown00



Prepare_LimmaVoom(g_1_0_g_25,g_2_1_g_25,g_3_2_g_25,g_22_3_g_25)
g_25_rMarkdown00 = Prepare_LimmaVoom.out.g_25_rMarkdown00


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
