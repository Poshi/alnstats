use noodles::sam::alignment::record::Cigar;
use noodles::sam::alignment::record::cigar::op::Kind;

pub trait CigarExt {
    fn query_alignment_length(&self) -> u32;

    /// Total length of the operations of the given kind.
    fn total_of(&self, kind: Kind) -> u32;

    /// Number of insertion and deletion operations.
    fn indel_events(&self) -> u32;

    /// Length of the soft clip at the 3' end of the read (ignoring hard clips).
    fn three_prime_soft_clip(&self, is_reverse: bool) -> u32;
}

impl<C> CigarExt for C
where
    C: Cigar,
{
    fn query_alignment_length(&self) -> u32 {
        self.iter().filter_map(Result::ok).fold(0, |acc, op| {
            acc + match op.kind() {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch | Kind::Insertion => {
                    op.len() as u32
                }
                _ => 0,
            }
        })
    }

    fn total_of(&self, kind: Kind) -> u32 {
        self.iter()
            .filter_map(Result::ok)
            .filter(|op| op.kind() == kind)
            .map(|op| op.len() as u32)
            .sum()
    }

    fn indel_events(&self) -> u32 {
        self.iter()
            .filter_map(Result::ok)
            .filter(|op| matches!(op.kind(), Kind::Insertion | Kind::Deletion))
            .count() as u32
    }

    fn three_prime_soft_clip(&self, is_reverse: bool) -> u32 {
        let ops: Vec<_> = self.iter().filter_map(Result::ok).collect();
        let mut from_three_prime: Box<dyn Iterator<Item = _>> = if is_reverse {
            Box::new(ops.iter())
        } else {
            Box::new(ops.iter().rev())
        };

        from_three_prime
            .find(|op| op.kind() != Kind::HardClip)
            .filter(|op| op.kind() == Kind::SoftClip)
            .map_or(0, |op| op.len() as u32)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::sam::record::Cigar;

    #[test]
    fn test_simple_match() {
        let cigar = Cigar::new(b"10M");
        assert_eq!(cigar.query_alignment_length(), 10);
    }

    #[test]
    fn test_match_and_insertion() {
        let cigar = Cigar::new(b"5M10I15M");
        assert_eq!(cigar.query_alignment_length(), 30);
    }

    #[test]
    fn test_match_and_deletion() {
        let cigar = Cigar::new(b"5M10D15M");
        assert_eq!(cigar.query_alignment_length(), 20);
    }

    #[test]
    fn test_complex_cigar() {
        let cigar = Cigar::new(b"10H20S5M1I2M4D");
        assert_eq!(cigar.query_alignment_length(), 8);
    }

    #[test]
    fn test_only_non_counting_ops() {
        let cigar = Cigar::new(b"10H20S30D40P50N");
        assert_eq!(cigar.query_alignment_length(), 0);
    }

    #[test]
    fn test_empty_cigar() {
        let cigar = Cigar::new(b"");
        assert_eq!(cigar.query_alignment_length(), 0);
    }

    #[test]
    fn test_total_of_and_indels() {
        let cigar = Cigar::new(b"5H3S10M2I5M1D4M2S");
        assert_eq!(cigar.total_of(Kind::SoftClip), 5);
        assert_eq!(cigar.total_of(Kind::HardClip), 5);
        assert_eq!(cigar.total_of(Kind::Match), 19);
        assert_eq!(cigar.indel_events(), 2);
    }

    #[test]
    fn test_three_prime_soft_clip() {
        let cigar = Cigar::new(b"5H3S10M2S4H");
        assert_eq!(cigar.three_prime_soft_clip(false), 2);
        assert_eq!(cigar.three_prime_soft_clip(true), 3);
        let cigar = Cigar::new(b"3S10M");
        assert_eq!(cigar.three_prime_soft_clip(false), 0);
        assert_eq!(cigar.three_prime_soft_clip(true), 3);
        assert_eq!(Cigar::new(b"").three_prime_soft_clip(false), 0);
    }

    #[test]
    fn test_sequence_match_and_mismatch() {
        let cigar = Cigar::new(b"5=10X15I");
        assert_eq!(cigar.query_alignment_length(), 30);
    }
}
