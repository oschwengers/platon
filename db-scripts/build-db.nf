#!/usr/bin/env nextflow

workflow {
    // 1/13 download incompatibility group signatures from CGE PlasmidFinder DB
    PLASMIDFINDER()

    // 2/13 download rRNA covariance models from Rfam
    rRNA()

    // 3/13 download AMR HMMs from NCBIfams
    AMR()

    // 4/13 build replication and conjugation HMMs
    NONREDUNDANT_BACTERIAL_PROTEINS()
    ch_NRP_input = NONREDUNDANT_BACTERIAL_PROTEINS.out.replication_clusters.splitCsv( sep: '\t' ).map {
        row -> row[0]
    }.combine(NONREDUNDANT_BACTERIAL_PROTEINS.out.replication).mix(
        NONREDUNDANT_BACTERIAL_PROTEINS.out.conjugation_clusters.splitCsv( sep: '\t' ).map {
            row -> row[0]
        }.combine(NONREDUNDANT_BACTERIAL_PROTEINS.out.conjugation)
    )

    extractNRP(ch_NRP_input)
    ch_geneClass_HMMs = extractNRP.out.clusterHMMs.filter { geneClass, _hmm ->
        geneClass == "replication" }.map { _geneClass, hmm -> hmm
    }.collectFile( name: "replication.hmm", storeDir: "." ).mix(
        extractNRP.out.clusterHMMs.filter { geneClass, _hmm ->
            geneClass == "conjugation"
        }.map { _geneClass, hmm -> hmm }.collectFile( name: "conjugation.hmm", storeDir: "." )
    )

    HMMPRESS(ch_geneClass_HMMs)

    // 5/15 build mobscan HMMs
    MOBSCAN()

    // 6/15 build oriT blastn database
    ORIT()

    // 7/15 download RefSeq reference plasmids
    PLASMIDS()

    // 8/15 download RefSeq chromosomes
    CHROMOSOMES_ASSEMBLIES()
    CHROMOSOMES(CHROMOSOMES_ASSEMBLIES.out.genomes.flatten())
    ch_chromosomes_fna = CHROMOSOMES.out.fna.collectFile( name: 'refseq-chromosomes.fna.gz', storeDir: ".")

    // 9/15 download NCBI taxonomy
    TAXONOMY()

    // 10/15 download UniProt UniRef90 clusters
    DOWNLOAD_UNIREF90()
    DOWNLOAD_UNIREF90_ACTIVE()
    GET_UNIREF90_CLUSTERS(DOWNLOAD_UNIREF90.out.uniref90_xml.combine(DOWNLOAD_UNIREF90_ACTIVE.out.uniref90_active).combine(TAXONOMY.out.taxdump))

    // 11/15: build complete protein cluster database
    BUILD_UNIREF90_DB(GET_UNIREF90_CLUSTERS.out.faa)

    // 12/15: count protein hits
    ch_orf_input = PLASMIDS.out.fna.splitFasta( by: 1, file: true, compress: true ).map { it -> ['p', it] }.mix(
        ch_chromosomes_fna.splitFasta( by: 1, file: true, compress: true ).map { it -> ['c', it] }
    )

    CALL_ORFS(ch_orf_input)

    ch_called_orfs = CALL_ORFS.out.cdss.branch { type ->
        plasmids: type[0] == 'p'
        chromosomes: type[0] == 'c'
    }

    ch_collected_called_orfs = ch_called_orfs.plasmids.map { _type, cdss ->
        cdss
    }.collectFile( name: 'plasmid.cdss.faa.gz', storeDir: "." ).map { it -> ['p', it] }.mix(
        ch_called_orfs.chromosomes.map { _type, cdss -> cdss }.collectFile( name: 'chromosomes.cdss.faa.gz', storeDir: "." ).map { it -> ['c', it] }
    )

    SEARCH_PROTS(ch_collected_called_orfs.combine(BUILD_UNIREF90_DB.out.diamond))
    ch_search_prots = SEARCH_PROTS.out.hits.branch { type, _hits ->
        plasmids: type == 'p'
        chromosomes: type == 'c'
    }
    ch_protein_hit_counts = MERGE_SEARCH_RESULTS(
        ch_search_prots.plasmids.map{ _type, hits -> hits},
        ch_search_prots.chromosomes.map{ _type, hits -> hits }
    ).hits

    // 13/15: calculate RDS, extract found MPS and rebuild database
    RDS(PLASMIDS.out.fna, ch_chromosomes_fna, ch_protein_hit_counts, GET_UNIREF90_CLUSTERS.out.faa, GET_UNIREF90_CLUSTERS.out.tsv)

    // 14/15: create artificial contigs
    ch_contig_generation_input = PLASMIDS.out.fna.map { it -> ['p', it] }.mix(ch_chromosomes_fna.map { it -> ['c', it] })

    CREATE_ARTIFICIAL_CONTIGS(ch_contig_generation_input)

    ch_artificial_contig_chunks = CREATE_ARTIFICIAL_CONTIGS.out.contigs.filter{ type, _contigs -> type == "p" }.map{
        _type, contigs -> contigs }.splitFasta( size: 512.MB, file: true, compress: true ).map { it -> ['p', it] }.mix(
        CREATE_ARTIFICIAL_CONTIGS.out.contigs.filter{ type, _contigs -> type == "c" }.map{
            _type, contigs -> contigs }.splitFasta( size: 512.MB, file: true, compress: true ).map { it -> ['c', it] }
    )

    // 15/15: compute RDS thresholds
    CALL_ARTIFICIAL_PROTS(ch_artificial_contig_chunks)
    SEARCH_ARTIFICIAL_PROTS(CALL_ARTIFICIAL_PROTS.out.cdss.combine(RDS.out.diamond))

    ch_artificial_plasmid_contigs = CREATE_ARTIFICIAL_CONTIGS.out.contigs.filter{ type, _contigs -> type == "p" }.map{
        _type, contigs -> contigs
    }
    ch_artificial_plasmid_cdss = SEARCH_ARTIFICIAL_PROTS.out.hits.filter{ type, _cdss, _hits -> type == "p" }.map{
        _type, cdss, _hits -> cdss
    }.collectFile( name: 'plasmid.faa.gz', storeDir: "." )
    ch_artificial_plasmid_hits = SEARCH_ARTIFICIAL_PROTS.out.hits.filter{ type, _cdss, _hits -> type == "p" }.map{
        _type, _cdss, hits -> hits
    }.collectFile( name: 'plasmid.hits.gz', storeDir: "." )
    ch_artificial_chromosome_contigs = CREATE_ARTIFICIAL_CONTIGS.out.contigs.filter{ type, _contigs -> type == "c" }.map{
        _type, contigs -> contigs
    }
    ch_artificial_chromosome_cdss = SEARCH_ARTIFICIAL_PROTS.out.hits.filter{ type, _cdss, _hits -> type == "c" }.map{
        _type, cdss, _hits -> cdss
    }.collectFile( name: 'chromosome.faa.gz', storeDir: "." )
    ch_artificial_chromosome_hits = SEARCH_ARTIFICIAL_PROTS.out.hits.filter{ type, _cdss, _hits -> type == "c" }.map{
        _type, _cdss, hits -> hits
    }.collectFile( name: 'chromosome.hits.gz', storeDir: "." )

    RDS_THRESHOLDS(RDS.out.tsv, ch_artificial_plasmid_contigs, ch_artificial_plasmid_cdss, ch_artificial_plasmid_hits, ch_artificial_chromosome_contigs, ch_artificial_chromosome_cdss, ch_artificial_chromosome_hits)
}


// 1/13
process PLASMIDFINDER {
    publishDir "./platon-db", mode: 'copy', pattern: "inc-types.fasta"
    executor 'local'

    output:
        path("inc-types.fasta")

    script:
    """
    echo "1/13: download incompatibility group signatures from CGE PlasmidFinder DB..."
    git clone https://bitbucket.org/genomicepidemiology/plasmidfinder_db.git
    for f in plasmidfinder_db/*.fsa; do
        cat \$f >> inc-types-raw.fasta
    done

    cat inc-types-raw.fasta | sed -r "s/^>([a-zA-Z0-9()]+)_([0-9]+)_(.*)_(.*)\$/>\1 \4/" | \
    awk '{ if (!/>/) { print toupper(\$0) } else { print \$1 }}' > inc-types.fasta
    rm -rf plasmidfinder_db inc-types-raw.fasta
    """
}


// 2/13
process rRNA {
    publishDir "./platon-db", mode: 'copy', pattern: "rRNA.i1*"
    memory { 8.GB * task.attempt }
    conda "infernal=1.1.5"
    executor 'local'

    output:
        path("rRNA.i1*")

    script:
    """
    echo "2/13: download rRNA covariance models from Rfam..."
    mkdir Rfam
    cd Rfam
    wget -c -nv -o log -nH https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/Rfam.tar.gz
    tar -xzf Rfam.tar.gz
    cd ..

    for f in \$(grep -E "5S ribosomal RNA|Bacterial small subunit ribosomal RNA|Bacterial large subunit ribosomal RNA" Rfam/*.cm | uniq | cut -d':' -f 1); do
        cat \$f >> rRNA
    done

    cmpress rRNA
    rm -r Rfam rRNA
    """
}


// 3/13
process AMR {
    publishDir "./platon-db", mode: 'copy', pattern: "ncbifam-amr.h3*"
    publishDir "./platon-db", mode: 'copy', pattern: "ncbifam-amr.tsv"
    memory { 8.GB * task.attempt }
    conda "hmmer=3.4"
    executor 'local'

    output:
        tuple path("ncbifam-amr.tsv"), path("ncbifam-amr.h3*")

    script:
    """
    echo "3/13: download AMR HMMs from NCBIfams..."
    wget -c -nv -o log -nH https://ftp.ncbi.nlm.nih.gov/hmm/NCBIfam-AMRFinder/latest/NCBIfam-AMRFinder.LIB
    mv NCBIfam-AMRFinder.LIB ncbifam-amr
    hmmpress ncbifam-amr
    rm ncbifam-amr
    wget -c -nv -o log -nH https://ftp.ncbi.nlm.nih.gov/hmm/NCBIfam-AMRFinder/latest/NCBIfam-AMRFinder.tsv
    mv NCBIfam-AMRFinder.tsv ncbifam-amr.tsv
    """
}


// 4/13
process NONREDUNDANT_BACTERIAL_PROTEINS {
    memory { 8.GB * task.attempt }
    conda "seqtk=1.5 pigz"
    executor 'local'

    output:
        path("replication.tsv"), emit: replication_clusters
        path("conjugation.tsv"), emit: conjugation_clusters
        tuple val("replication"), path("PCLA_proteins.txt"), path("clusters-proteins.faa"), emit: replication
        tuple val("conjugation"), path("PCLA_proteins.txt"), path("clusters-proteins.faa"), emit: conjugation

    script:
    // NCBI REfseq Mirror? https://ftp.funet.fi/pub/mirrors/ftp.ncbi.nlm.nih.gov/refseq/release/bacteria/
    // TODO getn new protein seqs for depracted WP_* accessions
    """
    echo "4/13: build HMMs..."
    wget -c -nv -o log -nH https://ftp.ncbi.nlm.nih.gov/genomes/CLUSTERS/PCLA_clusters.txt
    wget -c -nv -o log -nH https://ftp.ncbi.nlm.nih.gov/genomes/CLUSTERS/PCLA_proteins.txt

    # replication
    # Replication proteins: RepH, plasmid rep
    # Partitioning proteins: SopA, KorB, ParM, ParR, plasmid partition
    grep -E "RepH|SopA|KorB|ParM|ParR" PCLA_clusters.txt | cut -f2,3,4,8 > replication.tmp.tsv
    grep -i plasmid PCLA_clusters.txt | grep -E -i "rep|partition" | cut -f2,3,4,8 >> replication.tmp.tsv
    sort -u replication.tmp.tsv > replication.tsv
    cut -f1 replication.tsv > clusters.lst
    rm replication.tmp.tsv

    # conjugation
    grep -E "Tra[^ICG]|Trb[A-Z]|Trw[^ABC]|VirB[0-9]" PCLA_clusters.txt | cut -f2,3,4,8 | sort -u > conjugation.tsv
    cut -f1 conjugation.tsv >> clusters.lst

    grep -f clusters.lst PCLA_proteins.txt | cut -f2 > clusters-proteins.lst

    LATEST=\$(curl --silent --show-error --location 'https://ftp.ncbi.nlm.nih.gov/refseq/release/bacteria/' | grep "bacteria.wp_protein.*.protein.faa.gz" | cut -d'"' -f 2 | cut -d. -f 3 | sort -n | tail -n 1)
    for i in \$(seq 1 \$LATEST); do
        wget -c -nv -a log https://ftp.ncbi.nlm.nih.gov/refseq/release/bacteria/bacteria.wp_protein.\${i}.protein.faa.gz -O - | \
        pigz -dc | seqtk subseq - clusters-proteins.lst | seqtk seq -CU >> clusters-proteins.faa
    done
    """
}


// 4/13
process extractNRP {
    tag { "hmm-${cluster}" }
    executor 'local'
    maxForks 16
    cpus 4
    memory 1.GB
    // array params.array
    conda 'seqtk=1.5 muscle=5.3 hmmer=3.4.0'

    input:
        tuple val(cluster), val(geneClass), path(nrpcMapping), path(nrp)

    output:
        tuple val(geneClass), path("${geneClass}_${cluster}.hmm"), emit: clusterHMMs, optional: true

    script:
    """
    grep ${cluster} ${nrpcMapping} | cut -f2 > cluster-proteins.txt
    seqtk subseq ${nrp} cluster-proteins.txt > cluster-proteins.faa
    if [[ -s cluster-proteins.faa ]]; then
        NUMSEQS=\$(grep -c '>' cluster-proteins.faa)
        if [[ \$NUMSEQS -gt 1000 ]]; then
            muscle -align -super5 cluster-proteins.faa -output msa.fasta -threads ${task.cpus}
        else
            muscle -align cluster-proteins.faa -output msa.fasta -threads ${task.cpus}
        fi
        hmmbuild -n ${geneClass}_${cluster} --amino --cpu ${task.cpus} ${geneClass}_${cluster}.hmm msa.fasta
    fi
    """
}


// 4/13
process HMMPRESS {
    publishDir "./platon-db", mode: 'copy', pattern: "${geneClass}.h*"
    cpus 1
    memory 1.GB
    conda 'hmmer=3.4.0'

    input:
        path(hmm)

    output:
        tuple val(geneClass), path("${geneClass}.h*"), emit: geneClassHMMs

    script:
    geneClass = "${hmm.baseName}"
    """
    mv ${hmm} ${geneClass}
    hmmpress ${geneClass}
    """
}



// 5/15
process MOBSCAN {
    publishDir "./platon-db", mode: 'copy', pattern: "mobilization.h3*"
    memory { 8.GB * task.attempt }
    conda "hmmer=3.4"
    executor 'local'

    output:
        path("mobilization.h3*")

    script:
    """
    echo "5/15: build HMMs..."
    wget -c -nv -o log -nH https://castillo.dicom.unican.es/mobscan/data/mobfamdb/MOBfamDB.zip
    unzip MOBfamDB.zip
    mv MOBfamDB mobilization
    hmmpress mobilization
    rm -r MOBfamDB.zip aln mobilization
    """
}


// 6/15
process ORIT {
    publishDir "./platon-db", mode: 'copy', pattern: "orit.*"
    memory { 8.GB * task.attempt }
    conda "blast=2.17.0"
    executor 'local'

    output:
        path("orit.*")

    script:
    """
    echo "6/15: build oriT blastn database..."
    wget -c -nv -o log -nH https://zenodo.org/records/10304948/files/data.tar.gz
    tar -xvzf data.tar.gz
    mv data/orit.fas ./orit
    makeblastdb -dbtype nucl -in orit -title 'OriT'
    rm -r orit data.tar.gz data/
    """
}


// 7/15
process PLASMIDS {
    publishDir "./platon-db", mode: 'copy', pattern: "refseq-plasmids.n*"
    memory { 8.GB * task.attempt }
    conda "blast=2.17.0 seqtk=1.5 pigz"
    executor 'local'

    output:
        path("refseq-plasmids.fna"), emit: fna
        path("refseq-plasmids.tsv"), emit: tsv
        path("refseq-plasmids.n*"), emit: db

    script:
    """
    echo "7/15: download RefSeq reference plasmids..."
    wget -c -nv -o log https://ftp.ncbi.nlm.nih.gov/genomes/GENOME_REPORTS/plasmids.txt -O refseq-plasmids-raw.tsv
    grep 'Bacteria' refseq-plasmids-raw.tsv | cut -f1,5,6,8,9,10,11,12,15 > refseq-plasmids.tsv
    grep 'Bacteria' refseq-plasmids-raw.tsv | cut -f3 refseq-plasmids.tsv | grep -v '-' > refseq-plasmids-ids.txt

    LATEST=\$(curl --silent --show-error --location 'https://ftp.ncbi.nlm.nih.gov/refseq/release/plasmid/' | grep "plasmid.*.1.genomic.fna.gz" | cut -d'"' -f 2 | cut -d. -f 2 | sort -n | tail -n 1)
    INCREMENT=\$(curl --silent --show-error --location 'https://ftp.ncbi.nlm.nih.gov/refseq/release/plasmid/' | grep "plasmid.*.*.genomic.fna.gz" | cut -d'"' -f 2 | cut -d. -f 3 | sort -nu | tail -n 1)

    echo "latest: \$LATEST, increment: \$INCREMENT"

    for i in \$(seq 1 \$LATEST); do
        for j in \$(seq 1 \$INCREMENT); do
            wget -c -nv -a log -nH https://ftp.ncbi.nlm.nih.gov/refseq/release/plasmid/plasmid.\$i.\$j.genomic.fna.gz -O - | \
            pigz -dc | seqtk subseq - refseq-plasmids-ids.txt | seqtk seq -CU >> refseq-plasmids
        done
    done

    makeblastdb -dbtype nucl -in refseq-plasmids -title 'RefSeq Plasmids'
    mv refseq-plasmids refseq-plasmids.fna
    rm -r refseq-plasmids-raw.tsv refseq-plasmids-ids.txt
    """
}


// 8/15
process CHROMOSOMES_ASSEMBLIES {
    executor 'local'

    output:
        path("genomes_*"), emit: genomes

    script:
    """
    echo "8/15: download RefSeq chromosomes..."
    curl -s 'https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/assembly_summary.txt' | \
    awk -F "\t" '(\$12=="Complete Genome" || \$12=="Chromosome") && \$11=="latest"{print \$20}' | \
    awk 'BEGIN{FS=OFS="/";filesuffix="genomic.gbff.gz"}{ftpdir=\$0;asm=\$10;file=asm"_"filesuffix;print ftpdir,file}' | \
    awk '{if (\$0 != "na/_genomic.gbff.gz") print \$0}' | \
    sed 's/\\/\\/G/\\/G/g' | sed 's/\\.gbff/\\.fna/g' > all_genomes

    CHUNKSIZE=\$(wc -l all_genomes | awk '{print int(\$1/4)}')

    split -l \$CHUNKSIZE all_genomes genomes_
    """
}


process CHROMOSOMES {
    conda "bioawk pigz"
    executor 'local'
    cpus 16

    input:
        path(chunk)

    output:
        path("refseq-chromosomes.fna.gz"), emit: fna

    script:
    """
    wget -c -nv -o log -i ${chunk} -O - | pigz -dc | \
    bioawk -c fastx '{ if (length(\$seq) > 100000 && index(tolower(\$name), "plasmid") == 0 ) print ">"\$name" "\$comment;print \$seq }' | \
    pigz -6 -p ${task.cpus} > refseq-chromosomes.fna.gz
    """
}



// 9/15
process TAXONOMY {
    executor 'local'

    output:
        path("taxonomy"), emit: taxdump

    script:
    """
    echo "9/15: download NCBI taxonomy..."
    mkdir taxonomy
    cd taxonomy
    wget -c -nv -o log ftp://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
    tar -xzf taxdump.tar.gz
    cd ..
    """
}


// 10/15
process DOWNLOAD_UNIREF90 {
    executor 'local'

    output:
        path("uniref90.xml.gz"), emit: uniref90_xml

    script:
    """
    echo "10/15: download UniProt UniRef90 clusters..."
    wget -c -nv -o log https://ftp.expasy.org/databases/uniprot/current_release/uniref/uniref90/uniref90.xml.gz
    """
}

process DOWNLOAD_UNIREF90_ACTIVE {
    executor 'local'

    output:
        path("uniparc_active.fasta.gz"), emit: uniref90_active

    script:
    """
    echo "10/15: download UniProt UniRef90 clusters..."
    LATEST=\$(curl --silent --show-error --location 'https://ftp.expasy.org/databases/uniprot/current_release/uniparc/fasta/active/' | grep "uniparc_active_p" | cut -d'"' -f 6 | cut -d. -f 1 | cut -dp -f 3 | sort -n | tail -n 1)

    for i in \$(seq 1 \$LATEST); do
        wget -c -nv -a log https://ftp.expasy.org/databases/uniprot/current_release/uniparc/fasta/active/uniparc_active_p\$i.fasta.gz -O - >> uniparc_active.fasta.gz
    done
    """
}


// 10/15
process GET_UNIREF90_CLUSTERS {
    executor 'local'
    conda "biopython=1.88 lxml=6.1.3 xopen pigz"
    cpus 8
    memory 128.GB

    input:
        tuple path(uniref90_xml), path(uniparc_active), path(taxonomy)

    output:
        path("uniref90.faa.gz"), emit: faa
        path("uniref90.tsv.gz"), emit: tsv

    script:
    """
    uniref-extract-bacteria.py --taxonomy ${taxonomy}/nodes.dmp --xml ${uniref90_xml} --uniparc ${uniparc_active} \
    --fasta uniref90.faa.gz --tsv uniref90.tsv.gz --threads ${task.cpus}
    """
}


// 11/15
process BUILD_UNIREF90_DB {
    executor 'slurm'
    conda "diamond"
    cpus 8
    memory 4.GB

    input:
        path(uniref90)

    output:
        path("uniref90.dmnd"), emit: diamond

    script:
    """
    diamond makedb --in ${uniref90} --db uniref90 --threads ${task.cpus}
    """
}


// 12/15
process CALL_ORFS {
    executor 'local'
    maxForks 64
    //array params.array
    conda 'pyrodigal=3.7.1'


    input:
        tuple val(type), path("replicon.fna")

    output:
        tuple val(type), path('cdss.faa.gz'), emit: cdss

    script:
    if ( type == 'p' )
        """
        pyrodigal -i replicon.fna -a cdss.faa -p meta > /dev/null

        gzip -9 cdss.faa
        """
    else
        """
        pyrodigal -i replicon.fna -a cdss.faa > /dev/null

        gzip -9 cdss.faa
        """
}


// 12/15
process SEARCH_PROTS {
    cpus 64
    memory 256.GB
    //executor 'slurm'
    //queue params.long_queue
    //scratch true
    conda 'diamond=2.2.8'

    input:
        tuple val(type), path(cdss), path(pcDb)

    output:
        tuple val(type), path('output.tsv.zst'), emit: hits

    script:
    """
    diamond blastp --query ${cdss} --db ${pcDb} --fast --max-target-seqs 1 --id 90 --query-cover 80 --subject-cover 80 \
    --outfmt 6 sseqid -b20.0 -c1 --threads ${task.cpus} | sort --compress-program=zstd --parallel=${task.cpus} | \
    zstd -z -9 -T${task.cpus} > output.tsv.zst
    """
}


// 12/15
process MERGE_SEARCH_RESULTS {
     cpus 16
     memory 8.GB
     executor 'local'
     conda 'python xopen'

     input:
         path("plasmid_hits.tsv.zst")
         path("chomosome_hits.tsv.zst")

     output:
         path('protein-hit-counts.tsv.gz'), emit: hits

     script:
     """
     count_protein_hits.py --plasmid plasmid_hits.tsv.zst --chromosome chomosome_hits.tsv.zst --threads ${task.cpus}
     """
 }


// 13/15
process RDS {
    publishDir "./platon-db", mode: 'copy', pattern: "mps.dmnd"
    publishDir "./platon-db", mode: 'copy', pattern: "mps.tsv.gz"
    executor 'local'
    memory 48.GB
    conda "biopython=1.88 scipy=1.18.0 xopen diamond=2.2.8"

    input:
        path(refseq_plasmids_fna)
        path(refseq_chromosomes_fna)
        path(protein_hit_counts_tsv)
        path(uniref90_faa)
        path(uniref90_tsv)

    output:
        path("mps.faa.gz"), emit: faa
        path("mps.tsv.gz"), emit: tsv
        path("mps.dmnd"), emit: diamond
        path("mps.raw.tsv.gz"), emit: raw

    script:
    """
    setup-mps-db.py --plasmids ${refseq_plasmids_fna} --chromosomes ${refseq_chromosomes_fna} --counts ${protein_hit_counts_tsv} --cluster-seqs ${uniref90_faa} --cluster-info ${uniref90_tsv}

    diamond makedb --in mps.faa.gz --db mps
    """
}


// 14/15
process CREATE_ARTIFICIAL_CONTIGS {
    cpus 16
    conda 'xopen'

    input:
        tuple val(type), path(fasta)

    output:
        tuple val(type), path('artificial-contigs.fna.gz'), emit: contigs

    script:
    """
    generate_artificial_contigs.py --type ${type} --fasta ${fasta} --threads ${task.cpus}
    """
}


// 15/15
process CALL_ARTIFICIAL_PROTS {
    cpus 8
    memory 16.GB
    // executor 'slurm'
    // scratch true
    conda 'pyrodigal=3.7.1 pigz'

    input:
        tuple val(type), path(subSequence)

    output:
        tuple val(type), file("cdss.faa.gz"), emit: cdss

    script:
    """
    pyrodigal -i ${subSequence} -a cdss.faa -p meta -j ${task.cpus} > /dev/null
    pigz -9 -p ${task.cpus} cdss.faa
    """
}

process SEARCH_ARTIFICIAL_PROTS {
    cpus 8
    memory 32.GB
    // executor 'slurm'
    // scratch true
    conda 'diamond=2.2.8 pigz'

    input:
        tuple val(type), path(cdss), path(pcDb)

    output:
        tuple val(type), path(cdss), file("output.tsv.gz"), emit: hits

    script:
    """
    diamond blastp --query ${cdss} --db ${pcDb} --fast --max-target-seqs 1 --id 90 --query-cover 80 --subject-cover 80 \
    --threads ${task.cpus} -b20.0 -c1 --outfmt 6 qseqid sseqid --tmpdir /var/scratch | \
    pigz -9 -p ${task.cpus} > output.tsv.gz
    """
}
// --tmpdir /var/scratch


process RDS_THRESHOLDS {
    publishDir "./platon-db", mode: 'copy', pattern: "rds-metrics.tsv"
    conda 'python polars=2.2.0 biopython=1.88 xopen pigz'

    input:
        path(mps)
        path("plasmid.artificial-contigs.fna.gz")
        path("plasmid.cdss.faa.gz")
        path(plasmid_contig_hits)
        path("chromosome.artificial-contigs.fna.gz")
        path("chromosome.cdss.faa.gz")
        path(chromosome_contig_hits)

    output:
        path("rds-metrics.tsv"), emit: rds_metrics

    script:
    """
    pigz -dc plasmid.artificial-contigs.fna.gz | grep '>' | sed 's/>//g' | zstd -z -19 -T32 > plasmid.contigs.tsv.zst
    pigz -dc chromosome.artificial-contigs.fna.gz | grep '>' | sed 's/>//g' | zstd -z -19 -T32 > chromosome.contigs.tsv.zst
    pigz -dc plasmid.cdss.faa.gz | grep '>' | cut -d' ' -f 1 | sed 's/>//g' | zstd -z -19 -T32 > plasmid.cdss.tsv.zst
    pigz -dc chromosome.cdss.faa.gz | grep '>' | cut -d' ' -f 1 | sed 's/>//g' | zstd -z -19 -T32 > chromosome.cdss.tsv.zst

    compute_rds_threshold.py --mps ${mps} \
    --plasmid_contigs plasmid.contigs.tsv.zst --plasmid_faa plasmid.cdss.tsv.zst --plasmid_hits ${plasmid_contig_hits} \
    --chromosome_contigs chromosome.contigs.tsv.zst --chromosome_faa chromosome.cdss.tsv.zst --chromosome_hits ${chromosome_contig_hits} \
    --threads ${task.cpus}
    """
}
