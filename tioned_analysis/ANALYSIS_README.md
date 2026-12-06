# CoCrFeMnNi Mn event-conditioned postprocessing v1r2

## 打包修订记录

原 `v1` 包在服务器构建作业 `9147052` 中被合同测试阻断，分析数组 `9147053` 未启动，汇总作业 `9147054` 未运行。直接原因是合同测试把 Slurm 运行时 `.out/.err` 日志和 macOS `._*` AppleDouble 元数据误判为未列入哈希清单的静态源码。`v1r1` 仅修正这一静态/运行时文件边界，并增加对应回归测试；科学算法、事件定义、参数、输出命名和原始轨迹均未改变。该失败没有调用 LAMMPS，也没有读取或解析生产轨迹，没有自动重试。

`v1r1` 的构建作业 `9147066` 通过，但三副本数组 `9147067` 均在第0帧报 `invalid atom row`，汇总作业 `9147068` 因而失败。三条原始轨迹的完整 SHA-256 均已通过。副本1第0帧共有576000条14列原子记录，其中12805个 `inf` 全部位于 `c_ptm[2]`，且全部对应 `c_ptm[1]=0`；其他列没有无穷值。这是PTM未匹配时的缺失RMSD，而本分析不使用RMSD。`v1r2` 仅允许该精确组合；匹配成功的PTM出现无穷RMSD，以及其他任何非有限原子量，仍为硬失败。旧失败输出保留，科学算法、事件定义和参数不变。

## 目的与边界

本包只后处理已经完成的三副本 4.02 ns CoCrFeMnNi 零磁场静态梯度轨迹，不运行新的 MD，也不调用 LAMMPS。它回答论文一当前最关键的机制问题：Mn 在尝试进入种子连通有序固态时，哪些 Mn–X 局域化学环境和局域有序特征与“失败、确认后重熔、终点保留”相联系。

它不会修改已接受的界面定义，也不会用新的判据替换既有结果。每个副本重新得到的 Mn crossing/backjump/capture/remelt 计数必须与 `postprocess_production_v1/event_summary.csv` 逐项完全相同，否则该副本硬失败。

## 第一性原理式问题分解

1. **CALCULATED：事件事实。** 锚点是 Mn 首次进入“种子连通且 PTM=FCC/HCP 的固态”帧，确认捕获要求连续 10 ps。
2. **CALCULATED：条件局域环境。** 在锚点前后 `-10,-5,0,+5,+10 ps` 提取 Mn–Co/Cr/Fe/Mn/Ni 配位数、PTM、CNA、q4、q6 和相对界面位置。
3. **CALCULATED：匹配基线。** Warren–Cowley alpha 使用同一副本、同一前沿、同一帧的 30 Å 界面带成分作基线；同时保留原始邻居计数。
4. **ASSUMED：相关机制窗口。** 30 Å 足以覆盖事件前 10 ps 的界面邻域；超出或终端右删失不会补值，而是明确标成 unavailable。
5. **PENDING：因果机制。** “某种 Mn–X 作用导致捕获障碍”不能只由条件相关性直接证明，需与文献或后续预注册扰动验证结合。

## 事件结局

- `FAILED_BEFORE_CONFIRMATION`：进入有序固态后不足 10 ps 即失去固态身份。
- `REMELTED_AFTER_CONFIRMATION`：已满足 10 ps 确认，随后回到液态。
- `RETAINED_AT_TERMINAL`：确认后在 4.02 ns 终点仍为种子连通有序固态。
- `CONFIRMED_NOT_SOLID_AT_TERMINAL`：已确认，但终点不再满足有序固态且尚未回到液态。
- `CENSORED_AT_TERMINAL`：终点前剩余时间不足以判定确认；不是失败样本。

原子事件只用于计算副本内统计量；独立统计单位严格为三个 MD 副本。左右前沿是同一副本内配对观测，不作六个独立重复。

## 服务器运行时

- C++ 主解析器：GCC 11.3，单副本单核，Slurm 数组同时处理三个副本。
- Python 3.12：运行测试和三副本聚合，是主 Python 环境。
- Python 2.7.5-compatible：只执行最小源记录门和生成输入哈希回执；不读取大轨迹、不承担统计分析。
- 第三方 Python 包：无。
- 自动重试：无。
- 覆盖既有输出：禁止。

## 输入绑定

服务器目录结构应与已完成生产任务一致：本包目录、`replica_01`、`replica_02`、`replica_03` 位于同一 case 根目录。每个副本必须存在：

- `directional_production.lammpstrj`；
- 原生产的 `prepare_qc.json`、`production_qc.json`、`RUN_EXIT.json`、`RUN_COMPLETE.json`；
- 已接受后处理目录 `postprocess_production_v1/` 及其中的 `frame_metrics.csv`、`event_summary.csv`、`postrun_qc.json`、执行记录和 `trajectory.sha256`。

每个数组任务先执行一次完整 `sha256sum -c` 核对大轨迹，再运行解析器。聚合前再次核对本包和每个新输出的字节哈希。

## 输出

每个副本写入全新目录 `postprocess_mn_event_conditioned_v1r2/`：

- `mn_solid_attempts.csv`：事件、锚点、确认/丢失/回液时间与结局；
- `mn_attempt_features.csv`：五个时间偏移、三个截断半径下的 Mn–X 邻居计数及结构量；
- `mn_frame_context.csv`：逐帧、逐前沿的匹配界面带成分；
- `postrun_qc.json`：帧数、事件对账、特征完整性和失败原因；
- `input_receipt.json`、`postprocess_outputs.sha256`：源路径及字节哈希链。

三副本聚合目录为 `postprocess_mn_event_conditioned_ensemble_v1r2/`，包含结局统计、事件条件 Warren–Cowley SRO、保留减重熔/失败的副本内对比、PTM/CNA/q4/q6 汇总、证据矩阵及 ensemble QC。95% 区间只在三个副本估计量上计算，不在原子事件上制造伪重复；不足三个副本的条件对比明确标记为 `PENDING_INSUFFICIENT_REPLICAS`。

## 当前状态与待执行命令

- **CALCULATED（本地合成验证）：** 事件对账、右删失、邻居计数、三副本统计和哈希硬门测试已通过。
- **CALCULATED（服务器失败证据）：** 原 `v1` 构建作业 `9147052` 因打包合同误判而失败；三副本轨迹未被处理。
- **CALCULATED（服务器失败证据）：** `v1r1` 构建通过且三条轨迹哈希通过，但三个副本均因合法的 `ptm=0, ptm_rmsd=inf` 被解析器误拒；未处理任何完整帧。
- **PENDING（服务器真实轨迹）：** `v1r2` 尚未提交，尚无真实 Mn 条件局域环境结果。

上传并解压到生产 case 根目录后，唯一提交入口是：

```bash
bash submit_postprocess.sh
```

该入口只提交编译/测试、三副本纯后处理和聚合作业。执行前仍需用户明确确认。
