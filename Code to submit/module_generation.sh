#!/bin/bash

java -Xmx15G -jar /labs/mpsnyder/smwhite4/RMD/gem.jar RMD --g /labs/mpsnyder/smwhite4/Genome/hg38.chrom.sizes --format bed --tf_peak_file /labs/mpsnyder/smwhite4/RMD/K562_mydata/K562_commonFactors_only/K562.commonfiles.paths.txt --distance 150 --min_site 3 --out k562.common

/labs/mpsnyder/smwhite4/HDP/hdp/hdp/hdp --algorithm train --data k562.commonfactors.qval.previous212.102722/0_BS_clusters.k562.commonfactors.qval.previous212.102722.d150.min3.HDP.txt --eta 0.1 --directory k562.commonfactors.qval.previous212.102722 --random_seed 0 --init_topics 60 --max_iter 1000