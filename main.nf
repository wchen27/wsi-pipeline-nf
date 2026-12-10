#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

params.samplesheet     = null
params.outdir          = 'results'
params.limit           = -1
params.icc             = true
params.norm            = true
params.reference       = "${projectDir}/assets/tcga_reference.json"
params.stain_tiles     = 30
params.scaling         = 'p10-p90'
params.min_tissue      = '0.75'
params.histoqc_timeout = 2400
params.viz            = false
params.histoqc_viz     = false
params.trident_viz     = false
params.histoplus_weights = null
params.histoplus_tiles   = 0
params.histoplus_batch   = 16
params.histoplus_norm    = true
params.histoplus_plots   = false

def viz(flag) {
    (params.viz.toString() == 'true' || flag.toString() == 'true').toString()
}

def norm() {
    params.norm.toString() == 'true'
}

def icc() {
    params.icc.toString() == 'true'
}

def error_row(log) {
    """
    error=\$(grep -v -i warning ${log} | tail -n 1 | tr '\\t' ' ' | cut -c1-200)
    printf 'name\\terror\\n%s\\t%s\\n' "\$NAME" "\${error:-failed}" > "\$NAME.tsv"
    """
}

process STAIN_FIT {
    tag "$name"
    publishDir "${params.outdir}/stain", mode: 'copy', pattern: '*_fit.json'

    input:
    tuple val(name), path(slide)
    path reference

    output:
    path "${name}.tsv", emit: tsv
    tuple val(name), path("${name}_fit.json"), emit: fit, optional: true

    script:
    """
    stain_fit.py --slide ${slide} --name "${name}" --reference ${reference} --icc ${icc()} --tiles ${params.stain_tiles} --scaling ${params.scaling}
    """
}

process HISTOQC {
    tag "$name"
    publishDir "${params.outdir}/histoqc", mode: 'copy', pattern: "${name}"

    input:
    tuple val(name), path(slide), path(fit)

    output:
    path "${name}.tsv", emit: tsv
    path "${name}", optional: true

    script:
    def wrap = "read_wrap.py" + (icc() ? " --icc" : "") + (norm() ? " --fit ${fit}" : "")
    """
    NAME="${name}"
    histoqc.config --show v2.1 > v2.1.ini
    if timeout ${params.histoqc_timeout} ${wrap} histoqc ${slide} --outdir \$PWD/qc --config \$PWD/v2.1.ini --nprocesses 1 > histoqc.log 2>&1 \
        && hqc_row.py qc "${name}" . ${norm() ? "True" : "False"} >> histoqc.log 2>&1; then
        mkdir "${name}" && mv qc/*/*_mask_use.png "${name}/${name}_mask_use.png"
        if [ "${viz(params.histoqc_viz)}" = true ]; then
            d=\$(ls -d qc/*/ | head -n 1)
            base=\$(basename "\$d")
            for f in "\$d"*; do b=\$(basename "\$f"); mv "\$f" "${name}/${name}_\${b#\${base}_}"; done
        fi
    else
        ${error_row('histoqc.log')}
    fi
    """
}

process TRIDENT {
    tag "$name"
    publishDir "${params.outdir}/trident", mode: 'copy', pattern: "${name}*", saveAs: { it.endsWith('.tsv') ? null : it }

    input:
    tuple val(name), path(slide)

    output:
    path "${name}.tsv", emit: tsv
    path "${name}_tissue.jpg", optional: true
    path "${name}", optional: true

    script:
    def ext = slide.name.tokenize('.').last()
    def trident = icc() ? 'read_wrap.py --icc trident' : 'trident'
    """
    NAME="${name}"
    mkdir wsi
    ln -s \$PWD/${slide} "wsi/${name}.${ext}"
    run() { ${trident} batch -- --wsi_dir wsi --job_dir job --gpus -1 --max_workers 0 "\$@" >> trident.log 2>&1; }
    tiles() {
        for t in ${params.min_tissue}; do
            run --task coords --coords_dir tiles_\$t --mag 20 --patch_size 512 --overlap 0 --min_tissue_proportion \$t || return 1
        done
    }
    if run --task seg --segmenter otsu && tiles && trident_row.py "${name}" "wsi/${name}.${ext}" job >> trident.log 2>&1; then
        mkdir "${name}" && cp job/contours_geojson/*.geojson "${name}/"
        for d in job/tiles_*; do cp \$d/patches/*.h5 "${name}/\$(basename \$d).h5"; done
        if [ "${viz(params.trident_viz)}" = true ]; then
            cp job/contours/*.jpg "${name}/${name}_contours.jpg"
            cp job/thumbnails/*.jpg "${name}/${name}_thumbnail.jpg"
            for d in job/tiles_*; do cp \$d/visualization/*.jpg "${name}/${name}_\$(basename \$d).jpg"; done
        fi
    else
        ${error_row('trident.log')}
    fi
    """
}

process HISTOPLUS {
    tag "$name"
    publishDir "${params.outdir}/histoplus", mode: 'copy', pattern: "${name}"

    input:
    tuple val(name), path(slide), path(fit)
    path weights, stageAs: 'weights/*'

    output:
    path "${name}.tsv", emit: tsv
    path "${name}", optional: true

    script:
    def fit_arg = norm() && params.histoplus_norm.toString() == 'true' ? "--fit ${fit}" : ''
    """
    NAME="${name}"
    if ! histoplus_row.py --slide ${slide} --name "${name}" --weights weights --icc ${icc()} ${fit_arg} \
        --n_tiles ${params.histoplus_tiles} --batch_size ${params.histoplus_batch} --workers ${task.cpus} --plots ${viz(params.histoplus_plots)} > histoplus.log 2>&1; then
        ${error_row('histoplus.log')}
    fi
    """
}

process SUMMARY {
    publishDir params.outdir, mode: 'copy'

    input:
    path stain, stageAs: 'stain/*'
    path histoqc, stageAs: 'histoqc/*'
    path trident, stageAs: 'trident/*'
    path histoplus, stageAs: 'histoplus/*'
    path samplesheet, stageAs: 'samplesheet.csv'

    output:
    path 'wsi_results.tsv'
    path 'wsi_summary.txt'
    path 'index.html'

    script:
    """
    summarise.py ${norm() ? '' : '--off stain'} ${params.histoplus_weights ? '' : '--off histoplus'}
    """
}

workflow {
    if (!params.samplesheet) {
        error "Please give --samplesheet"
    }
    slides = Channel.fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true)
        .map { row -> tuple(row.name, file(row.Address)) }
    def limit = params.limit.toString().toInteger()
    if (limit > 0) {
        slides = slides.take(limit)
    }

    stain_tsv = Channel.empty()
    if (norm()) {
        STAIN_FIT(slides, file(params.reference, checkIfExists: true))
        fitted = slides.join(STAIN_FIT.out.fit)
        stain_tsv = STAIN_FIT.out.tsv
    } else {
        def no_fit = file("${projectDir}/assets/NO_FIT")
        fitted = slides.map { name, slide -> tuple(name, slide, no_fit) }
    }
    HISTOQC(fitted)
    TRIDENT(slides)
    histoplus_tsv = Channel.empty()
    if (params.histoplus_weights) {
        HISTOPLUS(fitted, Channel.fromPath("${params.histoplus_weights}/*.pt").collect())
        histoplus_tsv = HISTOPLUS.out.tsv
    }
    SUMMARY(
        stain_tsv.collect().ifEmpty([]),
        HISTOQC.out.tsv.collect().ifEmpty([]),
        TRIDENT.out.tsv.collect().ifEmpty([]),
        histoplus_tsv.collect().ifEmpty([]),
        file(params.samplesheet)
    )
}
