"""Read-only discovery and validation of BrainVision triplets."""
from pathlib import Path

from .config import CONDITIONS, CHANNELS


def recording_stem(subject: str, condition: str) -> str:
    if condition not in CONDITIONS:
        raise ValueError(f"Unsupported condition: {condition}")
    subject = str(subject).removeprefix("sub-")
    if not subject.isdigit():
        raise ValueError(f"Invalid subject: {subject}")
    return f"sub-{subject}_{CONDITIONS[condition]}"


def find_recording(data_root: Path, subject: str, condition: str) -> Path:
    """Resolve an exact header in either BIDS or original flat layouts."""
    stem = recording_stem(subject, condition)
    candidates = sorted(Path(data_root).rglob(f"{stem}.vhdr"))
    if not candidates:
        raise FileNotFoundError(f"Missing header: {stem}.vhdr")
    if len(candidates) > 1:
        raise ValueError(f"Ambiguous recording {stem}: use a clean data root")
    return candidates[0]


def validate_triplet(header: Path) -> dict:
    """Check referenced data/marker existence and complete multiplexed float32 frames."""
    header = Path(header)
    lines = header.read_text(encoding="utf-8-sig", errors="strict").splitlines()
    values = {}
    for line in lines:
        if "=" in line and not line.lstrip().startswith(";"):
            k, v = line.split("=", 1)
            values[k.strip()] = v.strip()
    for key in ("DataFile", "MarkerFile", "NumberOfChannels", "SamplingInterval", "BinaryFormat"):
        if key not in values:
            raise ValueError(f"Required key {key} absent in {header.name}")
    def safe_ref(name):
        if Path(name).name != name or "/" in name or "\\" in name:
            raise ValueError(f"Expected local filename, got {name!r}")
        path = header.parent / name
        if not path.is_file():
            raise FileNotFoundError(str(path))
        return path
    raw = safe_ref(values["DataFile"])
    marker = safe_ref(values["MarkerFile"])
    n_channels = int(values["NumberOfChannels"])
    fs = 1_000_000 / float(values["SamplingInterval"])
    if values["BinaryFormat"] != "IEEE_FLOAT_32" or values.get("DataOrientation") != "MULTIPLEXED":
        raise ValueError("Draft validator expects multiplexed IEEE_FLOAT_32 BrainVision recordings")
    frame_bytes = n_channels * 4
    n_bytes = raw.stat().st_size
    if n_bytes == 0 or n_bytes % frame_bytes:
        raise ValueError(f"Empty or incomplete EEG frame in {raw.name}: {n_bytes} bytes")
    samples = n_bytes // frame_bytes
    return dict(header=str(header), data=str(raw), marker=str(marker),
                n_channels=n_channels, sampling_hz=fs, samples=samples,
                duration_seconds=samples/fs)


def load_selected(header: Path):
    """Load only the selected EEG channels into memory; MNE is an optional extra."""
    validate_triplet(header)
    try:
        import mne
    except ImportError as exc:
        raise RuntimeError("Install the optional EEG dependencies: pip install -e '.[eeg]'") from exc
    raw = mne.io.read_raw_brainvision(str(header), preload=False, verbose="ERROR")
    missing = set(CHANNELS) - set(raw.ch_names)
    if missing:
        raise ValueError(f"Missing study channels: {sorted(missing)}")
    return raw.pick(list(CHANNELS)).reorder_channels(list(CHANNELS)).load_data(verbose="ERROR")
