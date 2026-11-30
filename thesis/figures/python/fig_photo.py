"""Fig. 1(b): labeled photo of the table after data taking (enclosure removed).
Source photo: ../setup_photo.jpg (cropped from the author's phone photo).  Run: python3 fig_photo.py
"""
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import thesis_style as S

S.apply()
im = mpimg.imread("../setup_photo.jpg")
h, w = im.shape[:2]
fig = plt.figure(figsize=(S.COL_W, S.COL_W * h / w))
ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(im); ax.axis("off")
box = dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85)
for txt, xy, xyt in (("Pump Optics\nand Crystal", (195, 90), (330, 40)),
                     ("SPCMs", (440, 380), (180, 450)),
                     ("Fiber Collimators", (200, 690), (60, 560)),
                     ("Oscilloscope", (860, 560), (760, 470)),
                     ("Fibers", (460, 700), (470, 840))):
    ax.annotate(txt, xy=xy, xytext=xyt, fontsize=6.5, ha="center", va="center", bbox=box,
                arrowprops=dict(arrowstyle="-|>", lw=0.7, color="white", mutation_scale=6, shrinkA=2, shrinkB=2))
ax.text(12, 12, r"\textbf{(b)}", fontsize=8, ha="left", va="top", bbox=box)
S.save(fig, "setup_photo")
