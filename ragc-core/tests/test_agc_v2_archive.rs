/// An archive of format 2, written by C++ AGC 2.1 (`agc create -k 17 -s 1000 -t 1 -d -o agc21.agc s1.fa s2.fa`),
/// decompresses to its input FASTA files.
use ragc_core::{Decompressor, DecompressorConfig, CNV_NUM};

#[test]
fn agc_2_1_archive_matches_its_fasta() {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/agc21");
    let mut dec = Decompressor::open(
        &format!("{dir}/agc21.agc"),
        DecompressorConfig { verbosity: 0 },
    )
    .unwrap();
    assert_eq!(dec.list_samples(), vec!["s1", "s2"]);
    for sample in ["s1", "s2"] {
        let fasta = std::fs::read_to_string(format!("{dir}/{sample}.fa")).unwrap();
        for record in fasta.split('>').skip(1) {
            let (name, seq) = record.split_once('\n').unwrap();
            let contig: Vec<u8> = dec
                .get_contig(sample, name)
                .unwrap()
                .iter()
                .map(|&b| CNV_NUM[b as usize])
                .collect();
            assert_eq!(
                String::from_utf8(contig).unwrap(),
                seq.replace('\n', ""),
                "{sample} {name}"
            );
            assert_eq!(
                dec.get_contig_length(sample, name).unwrap(),
                seq.replace('\n', "").len()
            );
        }
    }
}
