"""Render side projections directly from the recorded particle centers."""
import csv
import itertools
import sys
from pathlib import Path

import cv2
import numpy as np

for path in Path(sys.argv[1]).glob("*/particles.csv"):
    with path.open() as data:
        out = cv2.VideoWriter(str(path.with_name("side.mp4")), cv2.VideoWriter_fourcc(*"mp4v"), 30, (800, 640))
        assert out.isOpened()
        for step, rows in itertools.groupby(csv.DictReader(data), key=lambda r: int(r["step"])):
            frame = np.full((640, 800, 3), (35, 24, 16), np.uint8)
            for x in range(60, 741, 170):
                cv2.line(frame, (x, 80), (x, 590), (70, 55, 43))
            for y in range(80, 591, 170):
                cv2.line(frame, (60, y), (740, y), (70, 55, 43))
            for row in rows:
                x, z = float(row["x"]), float(row["z"])
                cv2.circle(frame, (round(60+340*x), round(590-340*z)), 5, (240, 203, 80), -1, cv2.LINE_AA)
            for y, label in [(48, f"{path.parent.name.upper()}     {step*.005:.3f} s"), (622, "Particle centers   /   X-Z view   /   Grid spacing 0.5 m")]:
                cv2.putText(frame, label, (60, y), cv2.FONT_HERSHEY_SIMPLEX, .75, (250, 245, 235), 1, cv2.LINE_AA)
            out.write(frame)
        out.release()
        video = cv2.VideoCapture(str(path.with_name("side.mp4")))
        assert video.read()[0] and video.get(cv2.CAP_PROP_FRAME_COUNT) == 101
        video.release()
        print(path.parent.name)
