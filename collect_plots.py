import os
import sys
import textwrap
from PIL import Image
import matplotlib.pyplot as plt

def collect_images(prefix, recursive=False):
    image_paths = []
    if recursive:
        for root, dirs, files in os.walk('.'):
            for f in files:
                if f.startswith(prefix) and f.endswith('.png'):
                    image_paths.append(os.path.join(root, f))
    else:
        image_paths = [f for f in os.listdir('.') if f.startswith(prefix) and f.endswith('.png')]
    return sorted(image_paths)

def wrap_label(label, width=25):
    return "\n".join(textwrap.wrap(label, width=width))

def create_image_grid(image_paths, output_file, title, prefix):
    if not image_paths:
        print(f"No images found for {title}")
        return

    images = [Image.open(path).resize((400, 300)) for path in image_paths]
    labels = [
        wrap_label(os.path.splitext(os.path.basename(path))[0].replace(prefix, "").lstrip("_"))
        for path in image_paths
    ]

    cols = min(4, len(images))
    rows = (len(images) + cols - 1) // cols

    fig_height = 4 * rows + max(0, rows - 2)
    fig, axes = plt.subplots(rows, cols, figsize=(16, fig_height))
    axes = axes.flatten() if hasattr(axes, 'flatten') else [axes]

    for ax, img, label in zip(axes, images, labels):
        ax.imshow(img)
        ax.axis('off')
        ax.set_title(label, fontsize=9)

    for ax in axes[len(images):]:
        ax.axis('off')

    fig.suptitle(wrap_label(title, 40), fontsize=16)  # Also wrap the main title if needed
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(output_file)
    plt.close()
    print(f"✅ Saved: {output_file}")

if __name__ == "__main__":
    if len(sys.argv) < 2 or len(sys.argv) > 3:
        print("Usage: python collect.py <prefix> [--recursive]")
        print("Example: python collect.py Curve_fit_Current")
        print("         python collect.py Curve_fit_Current --recursive")
        sys.exit(1)

    prefix = sys.argv[1]
    recursive = len(sys.argv) == 3 and sys.argv[2] == "--recursive"
    title = f"Grid of {prefix} figures"
    out_file = f"{prefix}_grid.png"

    image_paths = collect_images(prefix, recursive=recursive)
    create_image_grid(image_paths, out_file, title, prefix)
