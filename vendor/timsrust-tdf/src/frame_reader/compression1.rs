// Modified for XNova (2026-12-11) from timsrust-tdf 0.6.7 (Apache-2.0,
// MannLabs/timsrust): a scan's values are decoded as a run-length code of
// empty TOF bins ([`decode_scan`]), where timsrust read each gap as the
// distance between two events and so put every event after a scan's first
// one bin too low per event before it. See vendor/timsrust-tdf/XNOVA.md.

use lzf::decompress as lzf_decompress;
use timsrust_core::io::formats::binary::{BinaryError, BinaryReader};
use timsrust_core::utils::reader::Reader;
use timsrust_core::{
    FrameIons,
    // FrameIonsReader,
    // blobs::{Blob, BlobReader},
};

use crate::{TDFPath, TDFPathError, TDFPathLike};

const U32_SIZE: usize = std::mem::size_of::<u32>();
const HEADER_SIZE: usize = 2;
const BLOB_TYPE_SIZE: usize = std::mem::size_of::<u32>();

#[derive(Debug)]
pub(crate) struct TdfBlobReaderCompression1 {
    bin_file_reader: TdfBinFileReader,
    max_peaks_per_scan: usize,
}

impl TdfBlobReaderCompression1 {
    /// Get a TDF blob compressed with version 1
    /// Basically a reimplementation of the alphatims implementation
    /// Returns the uncompressed data compatible
    /// * scan_count: 4 bytes
    /// * scan_indices: (scan_count) * 4 bytes
    /// * scan: remaining bytes
    ///
    /// # Arguments
    /// * `offset` - The offset of the blob in the binary file
    /// * `max_peaks_per_scan` - The maximum number of peaks per scan
    /// * `data` - The compressed data
    /// * `max_peaks_per_scan` - The maximum number of peaks per scan from the metadata
    fn decompress_v1(
        &self,
        offset: usize,
        data: &[u8],
        max_peaks_per_scan: usize,
    ) -> Result<Vec<u8>, TdfBlobReaderErrorCompression1> {
        let scan_count = self
            .bin_file_reader
            .get_scan_count(offset)
            .ok_or(TdfBlobReaderErrorCompression1::NoScanCount)?;
        let max_peak_count = max_peaks_per_scan * 2;
        // if scan_count > 1000 {
        //     return Err(TdfBlobReaderErrorCompression1::ScanOffsetError);
        // }
        // if scan_count > 1000 {
        //     dbg!(offset, scan_count);
        // }
        let scan_offsets = data[..(scan_count + 1) * U32_SIZE]
            .chunks_exact(U32_SIZE)
            .map(|x| u32::from_le_bytes(x.try_into().unwrap()))
            .map(|x| x as usize - HEADER_SIZE * U32_SIZE)
            .collect::<Vec<usize>>();
        let mut tdf_bytes = vec![];
        let mut last_offset = scan_count as u32 + 1;
        let mut scan_bytes = last_offset.to_le_bytes().to_vec();
        for scan_index in 0..scan_count {
            let start = scan_offsets[scan_index];
            let end = scan_offsets[scan_index + 1];
            if start == end {
                scan_bytes.extend(last_offset.to_le_bytes());
                continue;
            }
            let decompressed_bytes = match lzf_decompress(
                &data[start..end],
                max_peak_count * U32_SIZE,
            ) {
                Ok(bytes) => bytes,
                Err(_) => {
                    return Err(TdfBlobReaderErrorCompression1::Decompression);
                },
            };
            if decompressed_bytes.len() % U32_SIZE != 0 {
                return Err(TdfBlobReaderErrorCompression1::CorruptData);
            }
            last_offset += decompressed_bytes.len() as u32 / U32_SIZE as u32;
            scan_bytes.extend(last_offset.to_le_bytes());
            tdf_bytes.extend(decompressed_bytes);
        }
        let mut blob_bytes = scan_bytes;
        blob_bytes.extend(tdf_bytes);
        Ok(blob_bytes)
    }

    pub(crate) fn set_max_peaks_per_scan(&mut self, max_peaks_per_scan: usize) {
        self.max_peaks_per_scan = max_peaks_per_scan;
    }

    pub(crate) fn new(
        path: Result<TDFPath, TDFPathError>,
    ) -> Result<Self, TdfBlobReaderErrorCompression1> {
        let bin_file_reader = TdfBinFileReader::new(path?)?;
        let reader = Self {
            bin_file_reader,
            max_peaks_per_scan: 0,
        };
        Ok(reader)
    }

    fn read_blob_at_offset(
        &self,
        offset: usize,
    ) -> Result<TdfBlobCompression1, TdfBlobReaderErrorCompression1> {
        let offset = self.bin_file_reader.global_file_offset + offset;
        let byte_count = self
            .bin_file_reader
            .get_byte_count(offset)
            .ok_or(TdfBlobReaderErrorCompression1::InvalidOffset(offset))?;
        let data = self
            .bin_file_reader
            .get_data(offset, byte_count)
            .ok_or(TdfBlobReaderErrorCompression1::CorruptData)?;
        if data.is_empty() {
            return Err(TdfBlobReaderErrorCompression1::EmptyData);
        }
        let blob = {
            let bytes =
                self.decompress_v1(offset, &data, self.max_peaks_per_scan)?;
            TdfBlobCompression1::new(std::borrow::Cow::Owned(bytes))?
        };
        Ok(blob)
    }
}

#[derive(Debug)]
struct TdfBinFileReader {
    binary_file: BinaryReader,
    global_file_offset: usize,
}

impl TdfBinFileReader {
    /// Get scan count, second 4 bytes of the blob
    ///
    fn get_scan_count(&self, offset: usize) -> Option<usize> {
        let start = offset + U32_SIZE;
        let end = start + U32_SIZE;
        let raw_scan_count = self.binary_file.read_range(start..end).ok()?;
        let scan_count =
            u32::from_le_bytes(raw_scan_count.try_into().ok()?) as usize;
        Some(scan_count)
    }

    fn new(
        path: impl TDFPathLike,
    ) -> Result<Self, TdfBlobReaderErrorCompression1> {
        let path = path.to_timstof_path()?;
        let bin_path = path.tdf_bin();
        let binary_file = BinaryReader::from(bin_path.as_ref())?;
        let reader = Self {
            binary_file,
            global_file_offset: 0,
        };
        Ok(reader)
    }

    fn get_byte_count(&self, offset: usize) -> Option<usize> {
        let start = offset;
        let end = start + U32_SIZE;
        let raw_byte_count = self.binary_file.read_range(start..end).ok()?;
        let byte_count =
            u32::from_le_bytes(raw_byte_count.try_into().ok()?) as usize;
        Some(byte_count)
    }

    fn get_data(&self, offset: usize, byte_count: usize) -> Option<Vec<u8>> {
        let start = offset + HEADER_SIZE * U32_SIZE;
        let end = offset + byte_count;
        self.binary_file.read_range(start..end).ok()
    }
}

#[allow(private_interfaces)]
#[derive(Debug, thiserror::Error)]
pub(crate) enum TdfBlobReaderErrorCompression1 {
    #[error("{0}")]
    TdfBlobCompression1(#[from] TdfBlobError),
    #[error("No binary data")]
    EmptyData,
    #[error("Data is corrupt")]
    CorruptData,
    #[error("Decompression fails")]
    Decompression,
    #[error("Invalid offset {0}")]
    InvalidOffset(usize),
    #[error("{0}")]
    TDFPathError(#[from] TDFPathError),
    #[error("{0}")]
    FileError(#[from] BinaryError),
    #[error("No scan count found")]
    NoScanCount,
    #[error("Corrupt frame")]
    CorruptFrame,
}

#[derive(Clone, Debug, Default, PartialEq)]
struct TdfBlobCompression1 {
    bytes: Vec<u8>,
}

impl TdfBlobCompression1 {
    fn concatenate_bytes(b1: u8, b2: u8, b3: u8, b4: u8) -> u32 {
        b1 as u32
            | ((b2 as u32) << 8)
            | ((b3 as u32) << 16)
            | ((b4 as u32) << 24)
    }

    fn len(&self) -> usize {
        self.bytes.len() / BLOB_TYPE_SIZE
    }

    fn new(bytes: std::borrow::Cow<[u8]>) -> Result<Self, TdfBlobError> {
        if !bytes.len().is_multiple_of(BLOB_TYPE_SIZE) {
            Err(TdfBlobError(bytes.len()))
        } else {
            Ok(Self {
                bytes: bytes.into_owned(),
            })
        }
    }

    fn get(&self, index: usize) -> Option<u32> {
        if index >= self.len() {
            None
        } else {
            let index = index * BLOB_TYPE_SIZE;
            Some(Self::concatenate_bytes(
                self.bytes[index],
                self.bytes[index + 1],
                self.bytes[index + 2],
                self.bytes[index + 3],
            ))
        }
    }

    /// The signed value at `index` (`index < self.len()`)
    fn value(&self, index: usize) -> i32 {
        let index = index * BLOB_TYPE_SIZE;
        i32::from_le_bytes([
            self.bytes[index],
            self.bytes[index + 1],
            self.bytes[index + 2],
            self.bytes[index + 3],
        ])
    }
}

/// One scan's values, a run-length code of its TOF bins from index 0: a
/// value `v < 0` is a run of `-v` empty bins, a value `v >= 0` the intensity
/// of the next bin (a stored 0 takes its bin and gives no event).
///
/// Bruker DataAnalysis 5.1 reads TDF compression type 1 this way: on a 2018
/// timsTOF Pro run (otofControl 5.1, PRIDE PXD014777) its MGF puts the peaks
/// it took from single events on these TOF indices (+0.024 bins, IQR 0.011,
/// 17,698 events), where timsrust 0.6.7 (and alphatims) read a gap as the
/// distance between two events (`-v` to the next one, one bin when there is
/// no gap): the same for a scan's first event, then one bin low per event
/// before it in the scan (+1.03 bins, IQR 3.0 against the MGF). A 2018 MS1
/// scan holds hundreds of events, so an ion's events were spread over
/// hundreds of ppm.
fn decode_scan(
    values: impl IntoIterator<Item = i32>,
    tof_indices: &mut Vec<u32>,
    intensities: &mut Vec<u32>,
) {
    let mut tof_index: u32 = 0;
    for value in values {
        if value < 0 {
            tof_index = tof_index.saturating_add(value.unsigned_abs());
        } else {
            if value > 0 {
                tof_indices.push(tof_index);
                intensities.push(value as u32);
            }
            tof_index = tof_index.saturating_add(1);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::decode_scan;

    fn decoded(values: &[i32]) -> (Vec<u32>, Vec<u32>) {
        let (mut tofs, mut intensities) = (vec![], vec![]);
        decode_scan(values.iter().copied(), &mut tofs, &mut intensities);
        (tofs, intensities)
    }

    #[test]
    fn a_gap_counts_empty_bins_and_each_intensity_takes_one() {
        // bins 0-4 empty, 5: 10, 6-8 empty, 9: 20, 10: 30, 11-12 empty, 13: 9
        assert_eq!(
            decoded(&[-5, 10, -3, 20, 30, -2, 9]),
            (vec![5, 9, 10, 13], vec![10, 20, 30, 9])
        );
    }

    #[test]
    fn a_scan_may_start_with_an_intensity_and_a_stored_zero_takes_its_bin() {
        assert_eq!(decoded(&[7, -2, 0, 4]), (vec![0, 4], vec![7, 4]));
        assert_eq!(decoded(&[]), (vec![], vec![]));
    }

    #[test]
    fn real_scan_events_keep_their_bins() {
        // frame 58812, scan 633 of the PXD014777 run A
        // (..._HYE124A_Slot1-7_1_891.d): DataAnalysis's MGF has the third
        // event (intensity 106) at TOF 248,703, not timsrust 0.6.7's 248,701
        let (tofs, _) = decoded(&[-104612, 72, -87394, 37, -56695, 106, -355, 55, -12574, 73]);
        assert_eq!(tofs, vec![104612, 192007, 248703, 249059, 261634]);
    }
}

#[derive(Debug, thiserror::Error)]
#[error("Length {0} is not a multiple of {BLOB_TYPE_SIZE}")]
struct TdfBlobError(usize);

impl Reader<FrameIons> for TdfBlobReaderCompression1 {
    type Error = TdfBlobReaderErrorCompression1;

    fn get(&self, index: usize) -> Result<FrameIons, Self::Error> {
        let blob = self.read_blob_at_offset(index)?;
        let mut scan_offsets = vec![0];
        let mut intensities = vec![];
        let mut tof_indices = vec![];
        let mut start: usize = blob
            .get(0)
            .ok_or(TdfBlobReaderErrorCompression1::CorruptFrame)?
            as usize;
        let scan_count = start - 1;
        for i in 0..scan_count {
            let end = blob
                .get(i + 1)
                .ok_or(TdfBlobReaderErrorCompression1::CorruptFrame)?
                as usize;
            if end < start || end > blob.len() {
                return Err(TdfBlobReaderErrorCompression1::CorruptFrame);
            }
            decode_scan(
                (start..end).map(|j| blob.value(j)),
                &mut tof_indices,
                &mut intensities,
            );
            start = end;
            scan_offsets.push(intensities.len());
        }
        let frame_ions = FrameIons::new(
            scan_offsets,
            tof_indices.iter().map(|&x| x.try_into().unwrap()).collect(),
            intensities.iter().map(|&x| x.try_into().unwrap()).collect(),
        );
        Ok(frame_ions)
    }
}
