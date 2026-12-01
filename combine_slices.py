import numpy as np
import imageio.v2 as imageio
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

def normalize_intensity(img, p_low=1, p_high=99):
    lo, hi = np.percentile(img, (p_low, p_high))
    img_n = (img - lo) / (hi - lo + 1e-12)
    img_n = np.clip(img_n, 0, 1)
    return img_n

def preprocess_slice(img, bg_sigma=20):
    img = img.astype(np.float32)
    img = normalize_intensity(img)
    return img


def process_single_time_step_channel1(t):
    """Processes all Z-slices for a single time point t."""
    z_start, z_end = 32, 56
    processed_stack = []
    
    try:
        for z in range(z_start, z_end + 1):
            fname = f"frames/frame_t{t:03d}_z{z:03d}_c001.tif"
            img = imageio.imread(fname)
            # Ensure we work with standard numpy arrays to avoid NumPy 2.0 warnings
            img_p = preprocess_slice(np.asarray(img), bg_sigma=20)
            processed_stack.append(img_p)

        proj = np.max(processed_stack, axis=0)

        # Save as 16-bit for PIV
        proj_uint16 = (proj * 65535).astype(np.uint16)
        output_path = f"PIV_frames/frame_t{t:03d}.tif"
        imageio.imwrite(output_path, proj_uint16)
        return f"Done: {t}"
    except Exception as e:
        return f"Error in frame {t}: {e}"

def process_single_time_step_channel2(t):
    """Processes all Z-slices for a single time point t."""
    z_start, z_end = 32, 56
    processed_stack = []
    
    try:
        for z in range(z_start, z_end + 1):
            fname = f"frames/frame_t{t:03d}_z{z:03d}_c002.tif"
            img = imageio.imread(fname)
            # Ensure we work with standard numpy arrays to avoid NumPy 2.0 warnings
            img_p = preprocess_slice(np.asarray(img), bg_sigma=80)
            processed_stack.append(img_p)

        proj = np.max(processed_stack, axis=0)
        
        # Save as 16-bit
        proj_uint16 = (proj * 65535).astype(np.uint16)
        output_path = f"PIV_Images/frame_t{t:03d}.png"
        imageio.imwrite(output_path, proj_uint16)
        return f"Done: {t}"
    except Exception as e:
        return f"Error in frame {t}: {e}"


if __name__ == "__main__":
    folder_path = Path("PIV_frames")
    folder_path.mkdir(parents=True, exist_ok=True)
    time_steps = range(1, 136)
    print("Starting parallel processing...")
    with ProcessPoolExecutor(max_workers=8) as executor:
        results = list(executor.map(process_single_time_step_channel1, time_steps))
    print("Processing channel 1 complete.")

    folder_path = Path("PIV_Images")
    folder_path.mkdir(parents=True, exist_ok=True)
    time_steps = range(1, 136)
    print("Starting parallel processing...")
    with ProcessPoolExecutor(max_workers=8) as executor:
        results = list(executor.map(process_single_time_step_channel2, time_steps))
    print("Processing channel 2 complete.")