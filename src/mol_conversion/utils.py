def _parse_multiframe_xyz_core(xyz_str: str):
    """
    Internal core parser: single pass through, returns both frame string list and comment list.
    Not exposed externally, only called by public functions.
    
    Args:
        xyz_str (str): Multi-frame XYZ string
        
    Returns:
        tuple: (frames list, comments list)
    """
    lines = xyz_str.strip().splitlines()
    frames = []
    comments = []
    i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        try:
            n_atoms = int(lines[i].strip())
        except ValueError:
            raise ValueError(f"Expected atom count at line {i+1}, got: {lines[i]}")

        if i + n_atoms + 2 > len(lines):
            raise ValueError(f"Incomplete frame starting at line {i+1}")

        comment = lines[i + 1] if i + 1 < len(lines) else ""

        frame_lines = lines[i : i + n_atoms + 2]
        frame_str = "\n".join(frame_lines) + "\n"

        frames.append(frame_str)
        comments.append(comment)

        i += n_atoms + 2

    return frames, comments


def split_multiframe_xyz(xyz_str: str):
    """
    Split multi-frame XYZ string into individual frame strings
    
    Args:
        xyz_str (str): Multi-frame XYZ string
        
    Returns:
        list: List of individual frame strings
    """
    frames, _ = _parse_multiframe_xyz_core(xyz_str)
    return frames


def split_multiframe_xyz_with_comments(xyz_str: str):
    """
    Split multi-frame XYZ string and return both frames and comments
    
    Args:
        xyz_str (str): Multi-frame XYZ string
        
    Returns:
        tuple: (frames list, comments list)
    """
    return _parse_multiframe_xyz_core(xyz_str)
