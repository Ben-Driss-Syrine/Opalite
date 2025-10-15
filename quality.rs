//! Quality score compression and processing.
//! 
//! This module provides functionality for compressing and decompressing
//! quality scores using different encoding schemes based on pipeline requirements.

use std::fmt;

/// Pipeline stage determines the required quality score precision.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PipelineStage {
    /// Initial quality filtering (1-bit precision)
    QualityFilter,
    /// Error correction (2-bit precision)
    ErrorCorrection,
    /// Sequence alignment (2-bit precision)
    Alignment,
    /// Variant calling (full 8-bit precision)
    VariantCalling,
}

/// Quality score storage with adaptive compression.
#[derive(Clone)]
pub struct QualityStorage {
    pub encoding: QualityEncoding,
    pub data: Vec<u8>,
}

/// Encoding method used for quality scores.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QualityEncoding {
    /// Full 8-bit Phred+33 encoding (no compression)
    Phred33,
    /// 2-bit encoding (4 quality bins)
    Binned4,
    /// 1-bit encoding (high/low quality)
    Binned2,
}

impl QualityStorage {
    /// Create a new quality storage from Phred+33 encoded scores.
    pub fn from_phred33(quality: &[u8]) -> Self {
        Self {
            encoding: QualityEncoding::Phred33,
            data: quality.to_vec(),
        }
    }

    /// Compress quality scores for a specific pipeline stage.
    pub fn compress_for_stage(&self, stage: PipelineStage) -> Self {
        match stage {
            PipelineStage::QualityFilter => self.encode_binned2(),
            PipelineStage::ErrorCorrection | PipelineStage::Alignment => self.encode_binned4(),
            PipelineStage::VariantCalling => self.clone(),
        }
    }

    /// Encode quality scores using 1-bit per value (high/low quality).
    fn encode_binned2(&self) -> Self {
        let mut encoded = Vec::with_capacity((self.data.len() + 7) / 8);
        
        for chunk in self.data.chunks(8) {
            let mut byte = 0u8;
            for (i, &q) in chunk.iter().enumerate() {
                // High quality: Q >= 20 (Phred33: ASCII >= 53)
                if q >= 53 {
                    byte |= 1 << i;
                }
            }
            encoded.push(byte);
        }
        
        Self {
            encoding: QualityEncoding::Binned2,
            data: encoded,
        }
    }

    /// Encode quality scores using 2-bit per value (4 quality bins).
    fn encode_binned4(&self) -> Self {
        let mut encoded = Vec::with_capacity((self.data.len() + 3) / 4);
        
        for chunk in self.data.chunks(4) {
            let mut byte = 0u8;
            for (i, &q) in chunk.iter().enumerate() {
                let phred = q.saturating_sub(33); // Convert ASCII to Phred
                let bin = match phred {
                    0..=15 => 0,   // Low quality
                    16..=25 => 1,  // Medium quality
                    26..=35 => 2,  // High quality
                    _ => 3,        // Excellent quality
                };
                byte |= bin << (i * 2);
            }
            encoded.push(byte);
        }
        
        Self {
            encoding: QualityEncoding::Binned4,
            data: encoded,
        }
    }

    /// Get the compression ratio (lower is better).
    pub fn compression_ratio(&self) -> f64 {
        match self.encoding {
            QualityEncoding::Phred33 => 1.0,
            QualityEncoding::Binned4 => 0.25,  // 2 bits per quality score
            QualityEncoding::Binned2 => 0.125, // 1 bit per quality score
        }
    }

    /// Get the memory usage in bytes.
    pub fn memory_usage(&self) -> usize {
        self.data.len()
    }
}

impl fmt::Debug for QualityStorage {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f, 
            "QualityStorage {{ encoding: {:?}, size: {} bytes, ratio: {:.1}% }}",
            self.encoding,
            self.data.len(),
            self.compression_ratio() * 100.0
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_quality_compression() {
        // High quality scores (all >= 53 in Phred33)
        let qual = b"IIIIIIIIIIIIIIII";
        let storage = QualityStorage::from_phred33(qual);
        
        // Test binned2 compression
        let binned2 = storage.compress_for_stage(PipelineStage::QualityFilter);
        assert_eq!(binned2.encoding, QualityEncoding::Binned2);
        assert_eq!(binned2.data.len(), 2); // 16 bits / 8 bits per byte = 2 bytes
        
        // Test binned4 compression
        let binned4 = storage.compress_for_stage(PipelineStage::Alignment);
        assert_eq!(binned4.encoding, QualityEncoding::Binned4);
        assert_eq!(binned4.data.len(), 4); // 16 * 2 bits / 8 bits per byte = 4 bytes
        
        // Test no compression
        let full = storage.compress_for_stage(PipelineStage::VariantCalling);
        assert_eq!(full.encoding, QualityEncoding::Phred33);
        assert_eq!(full.data.len(), qual.len());
    }
}
