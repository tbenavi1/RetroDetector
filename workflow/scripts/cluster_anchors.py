distance_threshold = 1000

cluster_chrom = ""
qname_to_AS = {}
with open(snakemake.input[0], "r") as input_AS_file, open(snakemake.output[0], "w") as output_AS_file:
	for line in input_AS_file:
		geneid, transcript, qname, read_start, read_stop, transcript, transcript_start, transcript_stop, chrom, ref_start, ref_stop, AS, direction = line.strip().split()
		ref_start, ref_stop, AS = int(ref_start), int(ref_stop), int(AS)
		transcript_start, transcript_stop = int(transcript_start), int(transcript_stop)
		if ref_start == ref_stop:
			continue
		if ref_start > ref_stop:
			ref_start, ref_stop = ref_stop, ref_start
		#if this is the same as previous cluster
		if (qname_to_AS and geneid == cluster_geneid and transcript == cluster_transcript
				and chrom == cluster_chrom and direction == cluster_direction
				and ref_start <= cluster_stop + distance_threshold):
			cluster_stop = max(cluster_stop, ref_stop)
			cluster_transcript_start = min(cluster_transcript_start, transcript_start)
			cluster_transcript_stop = max(cluster_transcript_stop, transcript_stop)
			previous_AS = qname_to_AS.get(qname, AS)
			qname_to_AS[qname] = max(previous_AS, AS)
		#else this is a new cluster
		else:
			#write previous cluster
			cluster_AS = 0
			for read_qname in qname_to_AS:
				read_AS = qname_to_AS[read_qname]
				cluster_AS += read_AS
			read_qnames = ",".join(read_qname for read_qname in qname_to_AS)
			if cluster_chrom:
				output_AS_file.write(f"{cluster_geneid}\t{cluster_transcript}:{cluster_transcript_start}-{cluster_transcript_stop}\t{cluster_chrom}:{cluster_start}-{cluster_stop}\t{cluster_AS}\t{cluster_direction}\t{read_qnames}\n")
			#initialize new cluster
			qname_to_AS = {}
			cluster_chrom = chrom
			cluster_direction = direction
			cluster_geneid = geneid
			cluster_transcript = transcript
			cluster_start = ref_start
			cluster_stop = ref_stop
			cluster_transcript_start = transcript_start
			cluster_transcript_stop = transcript_stop
			qname_to_AS[qname] = AS
	#write last cluster
	cluster_AS = 0
	for read_qname in qname_to_AS:
		read_AS = qname_to_AS[read_qname]
		cluster_AS += read_AS
	read_qnames = ",".join(read_qname for read_qname in qname_to_AS)
	if cluster_chrom:
		output_AS_file.write(f"{cluster_geneid}\t{cluster_transcript}:{cluster_transcript_start}-{cluster_transcript_stop}\t{cluster_chrom}:{cluster_start}-{cluster_stop}\t{cluster_AS}\t{cluster_direction}\t{read_qnames}\n")
