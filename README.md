# MotionGen Duty Cycle Analyzer

A lightweight Python tool for evaluating walking mechanisms designed in [MotionGen](https://motiongen.io/). The script extracts linkage geometry from a MotionGen PDF export, simulates one complete crank rotation, and estimates the stance phase, swing phase, and duty factor. It is intended to help compare linkage designs targeting a 50% duty factor.

## Installation

Install Python 3 and the required packages:

```bash
pip install pymupdf numpy scipy matplotlib
```

## Usage

1. Design a walking mechanism in MotionGen.
2. Export the mechanism as a PDF containing joint, link, and actuator information.
3. Run the Python script:

   ```bash
   python motiongen_duty_cycle.py
   ```

4. Select the exported PDF in the file selection window. Multiple PDFs can be selected to compare designs.
5. Review the calculated duty factor and foot trajectory. The script also saves CSV data and PNG plots alongside each PDF.

## Adjusting the stance tolerance

The tolerance defines how far above the lowest point of the foot trajectory a foot can be while still being classified as in stance. The default is 5 mm. To use a 10 mm tolerance, run:

```bash
python motiongen_duty_cycle.py --tolerance 10
```

To explicitly select a foot joint and motor speed:

```bash
python motiongen_duty_cycle.py --foot J6 --tolerance 10 --rpm 10
```

Without `--foot`, the script selects the joint with the lowest initial vertical coordinate. Use the same tolerance when comparing mechanisms.

## Duty factor

Duty factor (%) = (stance time / total cycle time) × 100

A 50% duty factor corresponds to equal stance and swing durations. The script estimates this using equally spaced crank angles, assuming constant crank speed.

## Limitations

The tool performs kinematic analysis, not physical ground-contact or stability simulation. It assumes a single rotary actuator between a fixed ground link and a driven crank. It was designed for the MotionGen PDF format used by the example six-bar mechanism; other topologies or export formats may not be supported. RPM is supplied by the user (default 10), not extracted from the PDF velocity graph. A 50% duty factor alone does not guarantee stable walking.
