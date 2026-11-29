# Cosmic web point data

`index.html` embeds two packed point sets (`WEB_2MRS_B64`, `WEB_SIM_B64`): 10-bit-per-axis Morton codes,
sorted, delta- and varint-encoded, then raw-deflated and base64'd (`common.encode`, decoded by `unpackWeb`).

1. **Real galaxies.** Download the 2MASS Redshift Survey from http://tdc-www.harvard.edu/2mrs/ and pack
   `catalog/2mrs_1175_done.dat` into `2mrs_positions.bin`: 8 bytes per galaxy, little-endian
   (u16 l·65535/360, i16 b·32767/90, u16 cz in km/s, i8 ZCAT type, u8 (K−2)·20). This file is not committed:
   the survey asks that its files not be redistributed. Then `python3 process_2mrs.py 2mrs_positions.bin`
   writes `2mrs.b64` (squashes fingers of God, fills the zone of avoidance, fits the selection function).
2. **Simulation.** `python3 pm.py 500 256 512 20261129` (box Mpc/h, particles and mesh per side, seed; ~45 min,
   ~8 GB RAM, needs numpy + scipy) writes `pos.npy` and `rho.npy`. Then
   `python3 process_sim.py <dir> 500 100000 0.8 0.3 1.2e9 0.3,1.0,1.8 8` picks the orientation that puts dense
   knots on the real superclusters and writes `sim.b64`.
3. Paste the two strings into `index.html`. `render.py` makes quick PNG projections for checking the look.
