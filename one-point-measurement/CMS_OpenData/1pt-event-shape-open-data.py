# %%
# 导入 NumPy、Matplotlib 和读取 CMS 公开数据用的 EnergyFlow。
import numpy as np
import matplotlib.pyplot as plt

import energyflow as ef

# %%
# 设置数据读取比例和喷注筛选条件。实际执行的 specs 要求校正后的 pT ≥ 375 GeV 且 |η| < 1.9，没有设置 425 GeV 的上限。
# use a fraction of the full datasets (amount=1.0 uses the full datasets)
amount = 1.0

# select jets with JEC-corrected pT in [375, 425] GeV and |eta| < 1.9, with "medium" quality
specs = ['375 <= corr_jet_pts', 'abs_jet_eta < 1.9']

# %%
# 读取通过筛选的 CMS 重建喷注。cms.particles 保存各喷注的粒子流候选体。
cms = ef.mod.load(*specs, dataset='cms', amount=amount)

# %%
# 在 −1 到 2 之间等距取 300 个实数指数 s，按计算顺序写入 exponent_array.dat。
# Define the ranges and grid size
x_start, x_end = -1, 2
grid_size = 300

# Create the grid for x and y
x_values = np.linspace(x_start, x_end, grid_size)

real_array = x_values

# If you want to flatten the array to a 1D array
exponent_array = real_array.flatten()

# Save the array to a .dat file
np.savetxt('exponent_array.dat', exponent_array)

# %%
# 查看选中的喷注数。Jupyter 会显示这个表达式的值，直接运行 Python 文件时不会自动打印。
len(cms.particles)

# %%
# 用单个组分的横动量 pT、快度 y 和质量 m 计算能量 E = √(m² + pT²) cosh(y)。
def compute_energy(particle_data):
    # particle information [pT, y, phi, m, PID, vertex]
    pT = particle_data[0]
    y = particle_data[1]
    m = particle_data[3]

    # Compute transverse mass and energy using numpy's functions
    m_T = np.sqrt(m**2 + pT**2)
    energy = m_T * np.cosh(y)

    return energy

# %%
# 逐个累加组分能量，得到一个喷注的总能量。
def compute_total_energy_in_jet(jet):
    total_energy = 0
    for particle in jet:
        # Compute the energy of the particle
        energy = compute_energy(particle)
        # Add up energy
        total_energy += energy

    return total_energy

# %%
# 同时计算一个喷注在各个 s 下的能量矩。先累加 E_i 的 s 次幂，再除以 E_jet 的 s 次幂，得到 Σ_i (E_i/E_jet)^s。
def compute_energy_exponents(jet, exponent_array):
    # Initialize zero energy
    total_energy = 0
    # Initialize a zero list to store the results
    accumulate_array = np.zeros_like(exponent_array)

    # Loop over each particle in the jet
    for particle in jet:
        # Compute the energy of the particle
        energy = compute_energy(particle)
        # Add up energy
        total_energy += energy
        # Compute energy^exponents for the current particle
        accumulate_array += energy**exponent_array


    # calculate normalization array using total energy
    normalization_array = total_energy**exponent_array
    result_array = accumulate_array/normalization_array


    return total_energy, result_array


# %%
# 按喷注总能量 E_jet 分箱，每箱宽 50 GeV，箱中心从 400 到 1100 GeV。
# Define the range and step size
range_start = 375
range_end = 1125
step_size = 50

# Create bins
bin_starts = np.arange(range_start, range_end, step_size)
bin_midpoints = bin_starts + step_size / 2  # Calculate bin midpoints

# %%
# 按原顺序分 17 块处理，每块最多 10 万个喷注。根据总能量归入左闭右开的能量箱。
# 每块分别写出各箱的喷注计数和实数矩的累加和，供后续合并并计算平均值。
for nn in range(17):
    count_arrays = {midpoint: 0 for midpoint in bin_midpoints}
    histogram_arrays = {midpoint: np.zeros_like(exponent_array) for midpoint in bin_midpoints}

    # Process each input in the list
    for jet in cms.particles[nn*100000:(nn+1)*100000]:
        # Call the function to get the number and array
        Etot, output_array = compute_energy_exponents(jet, exponent_array)

        # Determine which bin the number falls into
        for bin_start, midpoint in zip(bin_starts, bin_midpoints):
            bin_end = bin_start + step_size
            if bin_start <= Etot < bin_end:
                # Accumulate the array for this bin (using midpoint as key)
                histogram_arrays[midpoint] += output_array
                count_arrays[midpoint] += 1
                break

    # Export event count arrays to .dat files
    with open(f"event_count_values_{nn}.dat", "w") as file:
        # Loop through the dictionary and write each value
        for value in count_arrays.values():
            file.write(f"{value}\n")  # Write each value on a new line

    # Export accumulated arrays to .dat files
    for midpoint, array in histogram_arrays.items():
        # Generate the filename
        filename = f"output_{nn}_{midpoint}.dat"

        # Save the array to the .dat file
        # Use a custom format for complex numbers: "a + bj"
        np.savetxt(filename, array)  # Format: real + imaginary parts

        print(f"Exported {filename}")

# %%
