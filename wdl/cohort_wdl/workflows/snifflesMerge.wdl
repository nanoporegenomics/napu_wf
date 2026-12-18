version 1.0

# cohort sniffles merge 

workflow run_sniffles_merge{
  input {
    Array[File] snfFiles
    Array[String] snfSampleIDs
    File reference
    String cohort 
    Int numSamples
    Boolean phaseVariants = true
    String extraArgs = ""
  }


  call snifflesMerge_t as snifflesMerge{
    input:
        snfFiles  = snfFiles,
        snfSampleIDs = snfSampleIDs,
        referenceFa = reference,
        cohort = cohort,
        numSamples = numSamples,
        phaseVariants = phaseVariants,
        extraArgs = extraArgs
  }

  output{
    File snifflesVcf = snifflesMerge.snifflesVcf
    File snifflesVcfIdx = snifflesMerge.snifflesVcfIdx 
  }
}

task snifflesMerge_t {
  input {
    Array[File] snfFiles
    Array[String] snfSampleIDs
    Int threads = 64
    File referenceFa
    String cohort 
    Int numSamples 
    Boolean phaseVariants 
    String extraArgs 
    Int memSizeGb = 512
    Int diskSizeGb = 256
    File? resourceLogScript
  }

  String phaseArg = if phaseVariants then "--phase " else ""
  String maxInMemArg = if numSamples>20 then "--combine-max-inmemory-result ~{numSamples}" else ""

  command <<<
    set -o pipefail
    set -e
    set -u
    set -o xtrace
    
    # store sample ids and their associated localized snf files
    SNFS=(~{sep=" " snfFiles})
    IDS=(~{sep=" " snfSampleIDs})

    # check that they equal in length
    if [ "${#SNFS[@]}" -ne "${#IDS[@]}" ]; then
      echo "snfFiles and snfSampleIDs have different lengths" >&2
      exit 1
    fi

    # make the tsv snf \t id
    for i in "${!SNFS[@]}"; do
      printf '%s\t%s\n' "${SNFS[$i]}" "${IDS[$i]}"
    done > snf_input.tsv

    sniffles ~{phaseArg} ~{maxInMemArg} \
      --input snf_input.tsv \
      --vcf ~{cohort}_multisample.vcf.gz \
      --reference ~{referenceFa}


    # Multi-Sample SV Calling command:
    #sniffles ~{phaseArg} ~{maxInMemArg} --input ~{sep=" " snfFiles} --vcf ~{cohort}_multisample.vcf.gz --reference ~{referenceFa}


  >>>

  output {
    File snifflesVcf = "~{cohort}_multisample.vcf.gz"
    File snifflesVcfIdx = "~{cohort}_multisample.vcf.gz.tbi"
    File? toplog = "top.log"
  }

  runtime {
    preemptible: 0
    docker: "meredith705/card_sniffles:2.8.0" 
    cpu: threads
    memory: memSizeGb + " GB"
    disks: "local-disk " + diskSizeGb + " SSD"
  }
}
