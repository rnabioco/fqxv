//! Each stream that holds read lengths decodes the same with them coded.

use fqxv_range::lens::Form;

fn reads() -> (Vec<u32>, Vec<u8>) {
    let lens: Vec<u32> = (0..400).map(|i| 30 + i * 7 % 41).collect();
    let total: usize = lens.iter().map(|&l| l as usize).sum();
    let seq = (0..total)
        .map(|i| b"ACGTTGCAN"[(i * i / 7 + i / 300) % 9])
        .collect();
    (lens, seq)
}

#[test]
fn recoded_streams_round_trip() {
    let (lens, seq) = reads();
    let form = Form::Coded { members: 2 };

    let plain = fqxv_seq::encode(&lens, &seq, 5).expect("encode");
    let coded = fqxv_seq::recode_lens(plain.clone(), &lens, form);
    assert!(coded.len() < plain.len());
    assert_eq!(
        fqxv_seq::decode(&coded).unwrap(),
        (lens.clone(), seq.clone())
    );

    let plain = fqxv_seq::matchcm::encode(&lens, &seq).expect("encode");
    let coded = fqxv_seq::matchcm::recode_lens(plain.clone(), &lens, form);
    assert!(coded.len() < plain.len());
    let got = fqxv_seq::matchcm::decode(&coded).unwrap();
    assert_eq!(got, (lens.clone(), seq.clone()));

    let plain = fqxv_seq::graphcm::encode(&lens, &seq).expect("encode");
    let coded = fqxv_seq::graphcm::recode_lens(plain.clone(), &lens, form);
    assert!(coded.len() < plain.len());
    let got = fqxv_seq::graphcm::decode(&coded).unwrap();
    assert_eq!(got, (lens, seq));
}
