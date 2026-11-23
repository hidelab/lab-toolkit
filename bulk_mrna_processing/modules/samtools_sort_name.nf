process SAMTOOLS_SORT_NAME {
  tag "${meta.id}"

  input:
  tuple val(meta), path(bam)

  output:
  tuple val(meta), path("${meta.id}.nameSorted.bam"), emit: bam

  script:
  """
  samtools sort -n -@ ${task.cpus} -o ${meta.id}.nameSorted.bam ${bam}
  """
}
