# CMS 喷注的一点测量 · E1C 与 P1C

这个项目研究喷注内粒子的能量分配和横动量分配怎样随喷注能标变化。主分析用 CMS QCD 模拟样本，分别处理生成级喷注（Gen）和重建级喷注（Reco）。仓库也保留了基于 CMS Open Data 和 Pythia 的分析。

**[两页图解 · 从复数 F 到拟合斜率和切片](pdf/E1C_P1C_Complex_Slices.pdf)** · [图解源码](pdf/E1C_P1C_Complex_Slices.tex) · [复数分析](src/CMS_Complex/) · [提交与合并脚本](scripts/CMS_Complex/) · [论文第 7 节](https://arxiv.org/abs/2506.06431v1)

## 当前结果

下表选取所有喷注（`all`）在 $\nu=0.60+0.60i$ 的拟合结果。四组运行都使用 `QCD_Bin-PT-15to7000_flat2022_pythia8-RunIIISummer24` 样本，每组 673 个输入分块。表内是最终的 $1-\Delta_L$，保留五位小数。

| 喷注 | 粒子 $p_T$ 下限 | E1C | P1C |
|---|---:|---:|---:|
| Gen | 0.01 GeV | $1.03297+0.13176i$ | $1.02896+0.13302i$ |
| Gen | 1 GeV | $1.15196+0.10723i$ | $1.15180+0.10651i$ |
| Reco | 0.01 GeV | $1.11773+0.04385i$ | $1.11863+0.04202i$ |
| Reco | 1 GeV | $1.14968+0.03688i$ | $1.15039+0.03463i$ |

**对比 Gen 和 Reco 时要选相同的粒子阈值。** 当前复数源码中的 `ParticlePtCut` 默认为 [Gen 1 GeV](src/CMS_Complex/E1C_Gen.cpp) 和 [Reco 0.01 GeV](src/CMS_Complex/E1C_Reco.cpp)。改动阈值后需要重新生成分块。

[结果目录](pdf/) 还收录了以下图表。完整批次的 `output/`、ROOT 文件、作业日志和本地可执行文件留在计算环境中。

| 内容 | 文件 |
|---|---|
| Gen 复数分析交叉检查，使用 Chunk 0–5 | [实轴对照](pdf/Gen_Complex_Check.pdf) · [复数平均值](pdf/Gen_Compare_F.pdf) · [拟合斜率](pdf/Gen_Compare_Slopes.pdf) |
| 实数指数扫描，300 个指数点 | [Gen 拟合](pdf/Gen_Fits.pdf) · [Gen 轨迹](pdf/Gen_Trajectories.pdf) · [Reco 拟合](pdf/Reco_Fits.pdf) · [Reco 轨迹](pdf/Reco_Trajectories.pdf) |

## 从喷注到拟合曲线

对每个喷注 $j$，E1C 使用粒子的能量分数，P1C 使用粒子的横动量大小除以入选粒子横动量矢量和的模。

$$
z_{E,r}=\frac{E_r}{\sum_\ell E_\ell},\qquad
z_{P,r}=\frac{p_{T,r}}{\left|\sum_\ell\vec p_{T,\ell}\right|},\qquad
M_j(\nu)=\sum_{r\in j}z_r^{\nu-1}.
$$

固定 $\nu$，把喷注按 $p_T$ 分箱。箱中心 $Q_k$ 从 250 到 1000 GeV，间隔 50 GeV。每个箱先按生成器权重 $w_j$ 做复数平均，再取模和相位。

$$
F(\nu,Q_k)=\frac{\sum_{j\in k} w_j M_j(\nu)}{\sum_{j\in k}w_j},\qquad
x_k=\ln\frac{Q_k}{1\,\mathrm{GeV}}.
$$

若 $F\simeq A\exp[(C_R+iC_I)x]$，左图拟合模的自然对数，右图拟合沿 $Q$ 展开的相位。两图共用横坐标 $x$，每个有效箱在直线拟合中权重相同。

$$
\ln|F|\simeq\ln|A|+C_R x,\qquad
\phi\simeq\phi_0+C_I x,\qquad
1-\Delta_L=\nu+C_R+iC_I.
$$

拟合图的横坐标是 $x$。切片图固定 $\nu$ 的一个分量，横坐标是另一个分量。

表中 Gen、1 GeV 的 E1C 拟合给出 $C_R=0.55196$、$C_I=-0.49277$。加回 $\nu=0.60+0.60i$，就得到 $1.15196+0.10723i$。

## 运行 CMS 复数分析

### 准备环境和输入

- 本地使用 GCC、ROOT 6.26.14 和 FastJet 3.4.2。批量任务另需 HTCondor，以及提交节点和计算节点都能访问的共享目录。
- 按 `<数据目录>/<样本名>/Chunk<N>.root` 组织文件。输入树名为 `JetsAndDaughters`，分支见 [Gen](src/CMS_Complex/E1C_Gen.cpp) 和 [Reco](src/CMS_Complex/E1C_Reco.cpp) 的 `SetBranchAddress`。Reco 使用匹配到的 Gen 喷注标签。
- [SEAL.h](include/SEAL.h) 引用了外部 `ParticleInfo.h`。处理 `15to7000` 样本时，[Tool.h](include/Tool.h) 还会读取 `GeneratorWeightcut.root` 中的 `GeneratorWeightCutSmoothHist`。这两个文件需另行准备，并按本机位置修改路径。
- [Gen 提交脚本](scripts/CMS_Complex/E1C_Gen.sh) 和 [Reco 提交脚本](scripts/CMS_Complex/E1C_Reco.sh) 中的项目目录、样本目录、`files_block`、ROOT 和 FastJet 路径按当前集群配置。迁移时也要检查两个 `Merge_E1C_*.sh` 中的 ROOT 路径。

### 先预演，再提交

在仓库根目录执行。预演会编译、检查输入树并生成任务清单，不向队列提交作业。起止编号都包含在范围内。

```bash
START_CHUNK=0 END_CHUNK=5 bash scripts/CMS_Complex/E1C_Gen.sh --dry-run
START_CHUNK=0 END_CHUNK=5 bash scripts/CMS_Complex/E1C_Reco.sh --dry-run
```

检查脚本打印的运行目录中的 `jobs.txt` 和 `skipped.txt`。正式提交全部可用分块时运行下面两条命令。若只跑一部分，可继续指定 `START_CHUNK` 和 `END_CHUNK`。

```bash
bash scripts/CMS_Complex/E1C_Gen.sh
bash scripts/CMS_Complex/E1C_Reco.sh
```

每次运行生成独立的 `output/CMS_Complex_<Gen或Reco>_<时间戳>/`。作业完成后，分别进入两次**正式提交**的目录执行 `bash merge.sh`。脚本按样本核对 `hadd_*.txt`，合并分块的加权和，再调用 [Gen Merge](src/CMS_Complex/Merge_E1C_Gen.cpp) 或 [Reco Merge](src/CMS_Complex/Merge_E1C_Reco.cpp) 拟合和画图。同一目录重跑会覆盖同名结果。

### 用已有的合并文件重新拟合和画图

如果手头已有 `rootfile/merged_*.root`，只需 ROOT 和 C++ 编译器。以下示例从仓库根目录运行，先将 `run` 设为实际 Gen 运行目录。

```bash
run=output/CMS_Complex_Gen_20261223_134648
sample=QCD_Bin-PT-15to7000_flat2022_pythia8-RunIIISummer24
g++ -O2 src/CMS_Complex/Merge_E1C_Gen.cpp -o "$run/Merge_E1C_Gen" $(root-config --cflags --libs)
"$run/Merge_E1C_Gen" "$run/rootfile/merged_$sample.root" \
    "$run/rootfile/Gen_Complex_$sample.root" "$run/pdf/Gen_Complex_$sample.pdf"
```

### 输出文件怎么看

每次 Merge 默认生成 **6 份分布 PDF 和两套逐点拟合图**。完整切片在主 PDF 中，普通和严格筛选的切片各一份，三种选择各有一份三维图。默认网格覆盖 $0\leq\mathrm{Re}(\nu)\leq3$ 和 $0\leq\mathrm{Im}(\nu)\leq4$，步长均为 0.05，共 $61\times81=4941$ 点。分布图按 `all`、`q`、`g` 排列，每类先 E1C、再 P1C。

| 文件 | 内容 |
|---|---|
| `rootfile/merged_*.root` | 分块合并后的喷注计数、权重和及加权和 |
| `rootfile/{Gen,Reco}_Complex_*.root` | 每个观测量和类别下的 `Re_F`、`Im_F`、`Re_trajectory`、`Im_trajectory`、`max_phase_jump` 等，另存 `other` 类别 |
| 主 PDF | 共 18 页。每组依次画二维图、固定实部、固定虚部。两种切片固定值均为 0、0.2、…、3.0，同值同色 |
| `*_Fits/` | 固定虚部，逐页增加实部。9 份 PDF，每份 9 个虚部值，每个值 61 页 |
| `*_Fits_Re/` | 固定实部，逐页增加虚部。9 份 PDF，每份至多 7 个实部值，每个值 81 页 |
| `*_3D.pdf` | 6 页完整曲面，每页一组观测量和喷注类别 |
| `*_3D_quality.pdf`、`*_Slices_quality.pdf` | 各 6 页，使用普通直线筛选。切片左列固定虚部，右列固定实部，上下两行分别画轨迹的实部和虚部 |
| `*_3D_strict.pdf`、`*_Slices_strict.pdf` | 各 6 页，普通筛选后再检查滑窗和逐箱删除时的斜率稳定性，布局和普通版相同 |

两套逐点拟合图共用全区间拟合和稳定性检查结果，每套 4941 页。比如 $\nu=1.40+1.65i$ 在固定虚部的第 4 册第 395 页，也在固定实部的第 5 册第 34 页。只需轨迹图时，可把 [Merge_E1C.h](src/CMS_Complex/Merge_E1C.h) 的 `drawFits` 改成 `false` 后重新编译，质量筛选仍会运行。

**复核被舍弃的结果**时，先看 PDF 书签或页眉。每页有 `all`、`q`、`g` 三行，每行含 E1C 和 P1C，实部、虚部各有 6 条线。红色 `CUT` 和棕色 `STRICT` 分别给出普通版和严格版在两个分量上各自的剔除数。例如 `CUT Re 4/6 Im 0/6` 表示实部剔除 4 条，虚部全部保留。图中红色 `CUT` 表示该直线两种筛选均未通过，棕色 `S-CUT` 表示只在严格版被剔除。每页保留原始散点、拟合线、斜率、$R^2$ 和 RMSE。

每个拟合目录里的 `rejected_pages.csv` 和 `rejected_pages_strict.csv` 分别列出普通和严格筛选有舍弃结果的页，`page` 从各册第 1 页开始。`rejected_re` 和 `rejected_im` 分别统计实部、虚部的剔除数，原列 `rejected_count` 统计至少一个分量未通过的组数。六组结果分别标为 `keep`（均保留）、`logabs`（仅剔除实部）、`phase`（仅剔除虚部）、`both`（两者均剔除）或 `too_few_bins`（有效箱不足）。

三种三维图使用同一视角。左图画 $\mathrm{Im}(1-\Delta_L)$，右图画 $\mathrm{Re}(1-\Delta_L)$。每张图的底面左轴是 $\mathrm{Im}(\nu)$，右轴是 $\mathrm{Re}(\nu)$。

相邻有效 $p_T$ 箱之间的展开相位差绝对值超过 $\pi/2$ 时，主 PDF 的切片用空心圈标记。若还需要旧版 U 形区域和相位阈值筛选的 `*_3D_masked.pdf`，将 [Draw_Complex_Slices.h](src/CMS_Complex/Draw_Complex_Slices.h) 中的 `drawRegionMask` 改为 `true` 后重新编译。

### 按直线拟合质量和斜率稳定性筛选

普通版和严格版均在整个网格上逐点判断，各观测量、喷注类别独立筛选。对同一个 $\nu$，分别检验 $\ln|F|$ 和展开相位 $\phi$ 随 $\ln Q$ 的直线拟合。**实部和虚部独立筛选**。$\ln|F|$ 的拟合只影响实部，$\phi$ 的拟合只影响虚部。两种切片和三维图均按分量保留或断开。

- 普通版 `*_quality.pdf` 分别使用 `fit_keep_re` 和 `fit_keep_im`。至少有 3 个有效箱，要求 $R^2\ge 0.95$ **或** $\mathrm{RMSE}\le 0.02$。
- 严格版 `*_strict.pdf` 分别使用 `fit_keep_strict_re` 和 `fit_keep_strict_im`。该分量需通过普通筛选，16 个 $p_T$ 箱全部有效，且该分量通过下表的两项检查。缺箱时无法复现完整的 9 个连续窗口，严格版会隐藏该点。

| 拟合页标记 | 如何重拟合 | 最大相对偏移上限 |
|---|---|---|
| `Win8` | 每次连续取 8 箱，平移 1 箱，从 250–600 到 650–1000 GeV，共 9 次 | 10% |
| `Drop1` | 依次去掉 1 个不同的 $p_T$ 箱，用其余 15 箱拟合，共 16 次 | 5% |

两项检查均用全区间已展开的相位，按相同的等权最小二乘法重拟合。分别对 $s=\mathrm{Re}(c)$ 和 $s=\mathrm{Im}(c)$ 计算 $\max_k |s_k-s_{\rm full}|/|s_{\rm full}|$。比较的是斜率 $c$ 的各个分量，绘制的轨迹仍为 $\nu+c_{\rm full}$。拟合页显示两项最大偏移，超限值标为棕色。10% 和 5% 是可调的稳定性容差，不能解释为统计置信水平。

这里 $\mathrm{RMSE}=\sqrt{\sum_k(y_k-\hat y_k)^2/n}$，相位的单位是弧度。总离差平方和不超过 $10^{-20}$ 时，$R^2$ 记为 NaN，可凭小残差通过普通筛选。若全区间斜率绝对值不超过 $10^{-12}$，只有该项全部重拟合斜率也在这个零值容差内才记为 0% 且通过，否则记为 `inf` 并剔除。这样 $\mathrm{Im}(\nu)=0$ 上稳定的零相位线可以通过检查。接近零但超出容差的斜率仍按相对偏移判断。

默认参数在 [Merge_E1C.h](src/CMS_Complex/Merge_E1C.h) 的 `minFitBins`、`minR2`、`maxRMSE`、`windowBins`、`maxWindowShift`、`maxOmitShift` 和 `slopeZero` 中设置。修改后重新编译，用已有的合并文件运行。每组 ROOT 目录保留原始 $F$ 和完整轨迹，`fit_n`、`fit_r2_*`、`fit_rmse_*` 记录有效箱数、决定系数和均方根残差。各分量筛选表均以 1 表示保留，0 表示隐藏。为兼容已有脚本，`fit_keep` 和 `fit_keep_strict` 仍保存两分量的交集。只有旧 ROOT 缺少一整组分量表时，独立重画程序才会使用对应的交集表。

复查斜率时，将下列名称中的 `*` 换成 `logabs` 或 `phase`。缺箱时重拟合结果记为 NaN。

| ROOT 表 | 内容 |
|---|---|
| `fit_window_rel_*`、`fit_omit_rel_*` | 两项最大相对偏移，0.10 表示 10% |
| `fit_window_slope_*` | 各滑窗斜率，第三轴为窗口首箱的 $p_T$ 中心值，单位 GeV |
| `fit_omit_slope_*` | 各次逐箱删除的斜率，第三轴为被删箱的 $p_T$ 中心值，单位 GeV |

曲面仅绘制四角都通过的面片。切片遇到未通过的点就断开，孤立的合格点用圆点表示。三种切片固定实部时，横轴 $\mathrm{Im}(\nu)$ 均画到 4.0。取值和颜色见 [Draw_Complex_Slices.h](src/CMS_Complex/Draw_Complex_Slices.h)。

### 从最终 ROOT 文件重新画图

[Draw_Complex_Gen.cpp](src/draw/Draw_Complex_Gen.cpp) 会根据 Gen 或 Reco 的 ROOT 文件中已有的表重画完整图和相应的筛选图。旧文件可先用上面的 Merge 命令重新拟合。[Draw_Complex_3D.py](src/draw/Draw_Complex_3D.py) 使用 NumPy、uproot 和 Matplotlib 生成 PDF 与 PNG。生成离线交互图还需 Plotly。以下命令沿用上面的 `run` 和 `sample`，绘制 P1C 胶子喷注的普通筛选曲面。将 `--quality` 换成 `--strict` 绘制严格版，去掉该选项绘制完整曲面。

```bash
python3.8 src/draw/Draw_Complex_3D.py "$run/rootfile/Gen_Complex_$sample.root" \
    --observable P1C --flavor g --pt-cut 1 --quality --html
```

`--pt-cut` 只标注本次分析使用的粒子阈值。已验证的环境为 Python 3.8、NumPy 1.24.3、uproot 5.3.7、Matplotlib 3.7.5 和 Plotly 5.24.1。只生成 PDF 与 PNG 时可省略 `--html`，无需安装 Plotly。

### 实数指数分析

[CMS 实数分析](src/CMS_Real/) 和 [Gen](src/draw/Draw_E1C_P1C.cpp)、[Reco](src/draw/Draw_E1C_P1C_Reco.cpp) 实数绘图程序共用同一套指数网格。实数版的指数 $s$ 从 $-1$ 到 $2$，共 300 个点。

## CMS Open Data 与 Pythia 参考分析

[one-point-measurement/](one-point-measurement/) 保留了以下独立分析。它们使用的能标和归一化方式各有不同，比较时需核对 $Q$ 和 $z_i$ 的定义。

| 分析对象 | 哪些粒子参与求和 | 能量占比 $z_i$ | 拟合横轴 $Q$ |
|---|---|---|---|
| Pythia 正负电子碰撞 | 整个事件的末态粒子 | 粒子能量 / 碰撞质心能量 | 碰撞质心能量 |
| CMS 重建喷注 | 一个喷注的粒子流候选体 | 组分能量 / 该喷注所有组分的能量之和 | 重建喷注能量分箱的中心 |
| Pythia 质子碰撞 | 通过选择的单个喷注内的组分 | 组分能量 / 整个喷注的能量 | 喷注横动量 $p_T$ 窗口的中心 |

### CMS 开放数据的重建喷注分析

实数版和复数版都分为两步。Jupyter 用 Python 和 EnergyFlow 读数据、逐喷注求和、分块写表。同目录的 Mathematica notebook 再读这些表，按喷注数归一化并拟合。

| 文件 | 作用与输入输出 |
|---|---|
| [CMS 实数版 Python 脚本](one-point-measurement/CMS_OpenData/1pt-event-shape-open-data.py) · [对应的 Jupyter notebook](one-point-measurement/CMS_OpenData/1pt-event-shape-open-data.ipynb) | 实数版入口。`ef.mod.load(..., dataset='cms')` 读取 CMS 喷注。`compute_energy` 用组分的 $p_T,y,m$ 算能量，`compute_energy_exponents` 为每个喷注计算 300 个实数指数的加权和。最后按喷注能量分箱。 |
| [CMS_OpenData/read_data.nb](one-point-measurement/CMS_OpenData/read_data.nb) | 合并各块的加权和与喷注计数，得到每个能量箱的平均值。`fit$exponent` 对固定指数拟合平均值随喷注能量的变化，后续单元将斜率换成论文坐标并作图。 |
| [complex_exponent/CMS_OpenData/1pt-event-shape-open-data.ipynb](one-point-measurement/complex_exponent/CMS_OpenData/1pt-event-shape-open-data.ipynb) | CMS 复数版入口。使用同样的喷注和能量分箱，把指数换成 $100\times100$ 的复数网格，每个网格点保存复数加权和。 |
| [complex_exponent/CMS_OpenData/read_data.nb](one-point-measurement/complex_exponent/CMS_OpenData/read_data.nb) | 读取复数表，按箱归一化。`fixIm` 处理复对数沿能量方向的相位跳变，`cms$exponent` 拟合复斜率，后续单元分别绘制结果的实部和虚部。 |

两份 Jupyter 的显式选择都是校正后喷注 $p_T\ge375$ GeV、$|\eta|<1.9$。代码注释提到的 425 GeV 上限没有写入 `specs`。**选样用 $p_T$，分箱用 $E_{\rm jet}$**。箱宽为 50 GeV，箱中心为 400、450、…、1100 GeV。

每份 Jupyter 都在自己的工作目录写出以下文件，供同目录的 Mathematica 程序读取。

- `exponent_array.dat` 保存指数及其顺序。
- `output_<块号>_<箱中心>.dat` 保存该块、该箱内的加权和。
- `event_count_values_<块号>.dat` 保存该块内每个箱的**喷注数**。合并时先累加各块，再除以对应箱的总喷注数。

**当前版本的读写差异会影响复现。** 实数版 Python 写出的指数表没有表头，实数版 `read_data.nb` 却用 `Drop[...,1]` 删除第一行。照此运行，指数标签会与拟合值错开一位。复数版 Python 写 170 块、每块最多 10,000 个喷注，配套 `.nb` 的 `$readNumbers=155` 只读取前 155 块。实数版也固定只遍历 17 块、每块最多 100,000 个喷注。这些设置决定了最终曲线实际使用的样本和指数。

### Pythia 正负电子碰撞的实数指数分析

| 文件或目录 | 作用与输入输出 |
|---|---|
| [Pythia_e+e-/one_point_function.cpp](one-point-measurement/Pythia_e+e-/one_point_function.cpp) | 配置 Pythia 8，生成经 $\gamma^*/Z$ 到夸克对的事件。粒子循环检查 `isFinal()`，对 $s=0.01,0.03,\ldots,1.99$ 累加 $(E_i/Q)^s$。这一选择包含带电和中性末态粒子。 |
| [Pythia_e+e-/gluon/one_point_function.cpp](one-point-measurement/Pythia_e+e-/gluon/one_point_function.cpp) | 将产生过程换成 $H\to gg$，用同样的粒子循环和指数网格生成胶子通道的对照样本。 |
| [夸克通道 script.sh](one-point-measurement/Pythia_e+e-/script.sh) · [胶子通道 script.sh](one-point-measurement/Pythia_e+e-/gluon/script.sh) | 在各自目录通过 Docker 编译并运行同目录的 C++。默认从 250 到 1000 GeV 每隔 50 GeV 取一点，每点 100 万事件，开启强子化。 |
| [夸克 data_eec/](one-point-measurement/Pythia_e+e-/data_eec/) · [胶子 data_eec/](one-point-measurement/Pythia_e+e-/gluon/data_eec/) | 已生成的两列数值表。第一列是 $s$，第二列是所有事件的累加和。除以文件名给出的事件数即可得到每事件平均值。 |
| [Pythia_e+e-/read_data_all.nb](one-point-measurement/Pythia_e+e-/read_data_all.nb) | Mathematica 总分析。依次导入多个能量点、拟合斜率、计算理论轨迹并绘制比较图。`Import Data` 还引用 `minus_exponent/`、`higher_positive_values/` 等额外样本。这些目录没有随当前代码库提供。 |

### Pythia 正负电子碰撞的复数指数分析

这一部分自带从 16 个能量点的输入表到最终 CSV 的数据，可直接追踪一个复指数点如何得到拟合结果。

| 文件或目录 | 作用与输入输出 |
|---|---|
| [one_point_function.cpp](one-point-measurement/complex_exponent/Pythia_e+e-/one_point_function.cpp) · [run.sh](one-point-measurement/complex_exponent/Pythia_e+e-/run.sh) | C++ 在实部 $[-1,2]$、虚部 $[0,4]$ 内取 $200\times200$ 个格子中心，对每个末态粒子累加复数幂。`run.sh` 用 Docker 扫描 250–1000 GeV，默认每点 10 万个夸克通道事件。 |
| [exponent_list.dat](one-point-measurement/complex_exponent/Pythia_e+e-/exponent_list.dat) · [data_eec/](one-point-measurement/complex_exponent/Pythia_e+e-/data_eec/) | 前者存指数网格，后者每个文件存一个碰撞能量下的累加和。两者格式一致，每个网格点按“实部、虚部”成对写入。 |
| [analyze_data.nb](one-point-measurement/complex_exponent/Pythia_e+e-/analyze_data.nb) | Mathematica 分析。按事件数归一化，沿 $Q$ 处理复对数相位并拟合，绘制复数轨迹曲面。 |
| [extract_slope_exponent.py](one-point-measurement/complex_exponent/Pythia_e+e-/extract_slope_exponent.py) | 上述拟合的 Python 实现，使用 NumPy 和 Matplotlib。`load_inputs` 读表，`fit_log_slope` 拟合斜率，最后导出 CSV、NPZ、曲面图、切片图和拟合诊断图。 |
| [slope_exponent_outputs/ee_slope_exponent.csv](one-point-measurement/complex_exponent/Pythia_e+e-/slope_exponent_outputs/ee_slope_exponent.csv) | 已有的最终结果，共 40,000 行。每行对应一个 $s$，列中给出 $s$、$\nu$、斜率、$1-\Delta_L$、残差、$R^2$ 和相位修正次数。 |

### Pythia 质子碰撞的双喷注复数指数分析

| 文件 | 作用与输入输出 |
|---|---|
| [Pythia_pp/one_point_function.cpp](one-point-measurement/complex_exponent/Pythia_pp/one_point_function.cpp) | 生成 13.6 TeV 的 pp 事件，用 FastJet 的 anti-$k_T$ 算法（$R=0.4$）聚类。`is_dijet` 筛选双喷注，主循环从前两个喷注中选取 $p_T$ 落在 $Q\pm25$ GeV 的喷注。分别累加全部组分与带电组分的复数矩，两者都用完整喷注能量作分母。输出 ROOT 直方图及 `run_info` 计数。 |
| [Pythia_pp/run.sh](one-point-measurement/complex_exponent/Pythia_pp/run.sh) | 查找 Pythia 8、FastJet 和 ROOT，编译 C++，按硬过程、强子化开关和 $Q$ 拆分任务，最后用 `hadd` 合并成 `*jets_combined.root`。默认每组配置启动 200 个并行任务。`TOTAL_EVENTS` 用来设定目标喷注数，程序持续生成事件，直到通过选择的喷注数达到 `TOTAL_EVENTS` 的两倍。 |
| [Pythia_pp/analyze_q_dependence_pp.ipynb](one-point-measurement/complex_exponent/Pythia_pp/analyze_q_dependence_pp.ipynb) | 用 uproot 读取合并后的 ROOT 文件，默认选 `Quark/hadron/all`。以 `run_info` 中实际接受的喷注数归一化，在每个复指数点拟合斜率，输出 NPZ、曲面、切片和拟合图。当前仓库提供生成与分析代码，运行此 notebook 需要先准备合并后的 ROOT 输入。 |
| [Pythia_pp/q_dependence_extraction_method.tex](one-point-measurement/complex_exponent/Pythia_pp/q_dependence_extraction_method.tex) | 中文方法说明。对照 pp 和正负电子两种实现，解释能量尺度、归一化、复对数相位处理以及如何解释夸克和胶子样本。 |

在 pp 代码中，`Quark` 选择硬过程 `qq2qq`，`Gluon` 选择 `gg2gg`，`Mixed` 开启全部硬 QCD 过程。这些名称标记生成样本的硬散射通道。每个喷注的选择依据是重建后的运动学。
