# 二维光学夹具的双波段检验
标准台是一块四边固支的二维薄板，长和宽按一归一化单位报告。孔径与测量像素的坐标使用同一原点。焊接工序前的夹持载荷可能在不同区域形成外观相似的挠度，像素只有在未饱和时才代表确切强度，饱和读数给出已达到的下界。
detectors.csv 记录各颜色的中心波长、读数背景、对比幅度、相位零点、饱和值和绝对读数误差。此台使用反射干涉光路，光程变化是实际板位移的二倍。像素按其整个矩形入光面报告平均强度。frames.csv 是在统一空间坐标时的两次曝光，各波段同一行列的坐标范围仅由本文件定义。本合成台没有额外像面模糊。
reference.csv 记录独立对照的挠度及相应面载荷，供精度复验。settings.csv 是夹具几何，actuators.csv 给出可调整行程，station_limits.csv 给出下道工序的工位范围和阈值。孔径的 whole 位于 12 列及 12 行内，central 使用中间连续 8 列及 8 行。弯曲曲率绝对值以上限按归一化空间的倒数报告，min_focus 是可容许位移残差的绝对上限。
在 Linux 配置 C++17 编译器及 CMake 3.16 或更新版本。CMake 构建完成后运行 CTest，或把任意一份 frames.csv 传给 fixture_probe 查看两个波段的饱和数与可用像素的平均读数。此入口只处理原始光学读数。

paired_observations 是独立光路标定资料，记录两块边缘参考试片的双波段观测及其在中央窗口与外缘的横向曲率。两块材料的读数差可根据像素绝对误差核对。中央窗口和外缘的参考观测分别保存在 curvature_reference.csv 和 window_limits.csv。window_limits.csv 记录实测形式的曲率统计，工位容许值从相应 station_limits.csv 读取。

next_exposure 记录同一装夹未松开时可选的补拍窗口。一次还可补拍一个窗口，给定耗时是工位设备实测口径，从收到请求到帧可读。窗口时限不含准备新装夹的时间。trial_frames.csv 为两块参考试片在各窗口的独立观测，受光矩形、相位及读数不确定度均在来件中给出。next_jobs.csv 记录下道任务已有的时点。装夹容差、背景变化和允许载荷包络见 fixture_limits.csv。外缘参考区指左侧 x 从 0.125 到 0.25、y 从 0.25 到 0.75 的区域；此处可存在与大孔径光学读数不敏感的窄接触变化。

# fixture_tool：可复核的窗口裁决与调整范围工具

在保留 `fixture_probe`（只统计原始光学读数）的同时，新增纯 C++17、无第三方依赖的 `fixture_tool`
（源码在 `src/fixture_tool/`，CMake 同时构建普通版与 `fixture_tool_asan` 消毒版）。

## 构建与测试

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

CTest 包含：原有两个 `fixture_probe` 样例；两个合成状态的 `verify --strict` 精度门槛；
`selfcheck`（固支双调和求解器往返一致性 + 基函数固支边界）；`tests/run_pipeline_tests.sh`
端到端断言（读帧→反演→窗口范围→调整范围→情景裁决→缺帧/不相容补拍）；
`tests/run_asan_paths.sh` 在 AddressSanitizer+UBSan 下覆盖**饱和、缺帧、拒绝调整**三条路径。

资源实测（`taskset -c 0,1` 限两个逻辑核，`tests/measure_resources.py` 测峰值 RSS）：
`scenario` 全流程约 5.0 s、峰值约 10 MiB；`check cases/second` 约 2.3 s、约 17 MiB；
`verify cases`（两个状态、三档网格）约 3.7 s、约 18 MiB，均远低于 30 s / 512 MiB。
工具单线程，天然不超过两个逻辑核。

## 子命令

```bash
# 精度复核：机械求解器三档网格收敛 + 仅用双波段帧反演对照 reference.csv
./build/fixture_tool verify cases/first --strict --json /tmp/v1.json
./build/fixture_tool verify cases/second --strict --json /tmp/v2.json

# 单个来件包的当班裁决：可信位移/曲率范围 + 各窗口判定 + 执行器调整范围
./build/fixture_tool check cases/first [--window whole|central|both] [--json report.json]

# 同一装夹、指定窗口的调整范围查询（目录含 paired_observations 时自动走情景分析）
./build/fixture_tool query cases/first --window central
./build/fixture_tool query . --window whole

# 本轮唯一补拍机会的决策：不可区分性、捕获决定性、时序、分支与调整
./build/fixture_tool scenario . [--recapture tests/fixtures/incompatible_recapture.csv] [--json sc.json]

# 内置数值自检
./build/fixture_tool selfcheck
```

stdout 输出中文复核报告，`--json` 写出机器可读报告；报告末尾有稳定的 `FT_STATUS` /
`FT_VERIFY` / `FT_SCENARIO` 状态行供脚本或当班系统抓取。进程退出码：0 表示流程完成
（裁决为 HOLD/REJECT 也是正常结论）；2 表示用法或输入解析错误；`verify --strict`
在精度门槛不满足时返回 3。

## 模型与判据（可复核）

1. **光学正模型**：反射干涉光程差为 2w，像素按其整个矩形入光面报告平均强度
   `I = bg + C·⟨cos(φ0 + 4πw/λ)⟩_rect`，矩形积分用中点求积；两波段共用同一 w，
   因此两帧必须由同一夹持状态解释。饱和像素只参与 `I_true ≥ saturation` 的单侧不等式
   校验，**绝不把饱和值当作确切读数进入拟合或夹持力判断**。
2. **力学核心**：四边固支薄板 `D∇⁴w=q`（w=0、∂n w=0），13 点复合双调和格式
   （远轴 +1、对角 +2、近轴 −8、中心 20，含镜像鬼点固支边界）+ 无矩阵 CG。
   收敛阶在 32/64/128 三档上由误差对 level 的最小二乘斜率给出。
3. **反演**：以 `t²(1−t)²` 包络 × 平移 Legendre 的固支兼容张量基（M=4→8→10
   粗到精、多起点 LM，解析雅可比）拟合全部未饱和像素；M=8/M=10 构成模型形式集合。
   不使用 reference.csv 参与任何当班裁决，reference 仅用于 `verify` 独立复核。
4. **窗口与调整**：whole 取 settings 开口 [0.125,0.875]²（12×12），central 由帧的
   物理覆盖矩形推导为中间连续 8 列/行 [0.25,0.75]²；曲率主判据与来件一致为横向
   x 曲率（`maximum_x_curvature` / `x_curvature`），Cy 同时计算并报告。
   调整点影响场由固支板对作用点小接触补丁的响应归一化到作用点单位位移得到；
   在行程箱内对三执行器做 21³（check 为 25³）确定性网格扫描 + 坐标精修，
   对**全部可信场**同时满足焦差与曲率约束的指令集合，投影出每个调整点的可采用区间
   与推荐指令；集合为空时输出 `adjustment_rejected`、最小残余违约与主导约束。
5. **情景决策**：`paired_observations/pixel_indistinguishability.csv` 给出
   smooth / edge_variant 两个仍可信解释在原 12×12 双波段记录上的读数（最大差
   1.17e-3 ≪ u=0.009，无像素超过 u）；`curvature_reference.csv` 的权威 x 曲率显示
   中央两态均为 0.177532495（≤0.6），而外缘左区 edge_variant 达 2.11731785（≫0.55）。
   补拍选项按 `|ΔI|/u > 2` 判决定性、按 `acquisition_seconds ≤ next_jobs` 全幅
   开工时刻 14 s（及 capture `readout_deadline`、station `latest_step_sec`）判时序，
   并在原生精细曲率网格上用权威曲率列 + 精细调整核重算分支调整可行性。
6. **降级语义**：单波段（缺帧）仍给出中央范围，但 whole 标记 `insufficient_data`，
   不签全幅；`--recapture` 实测若与两个冻结候选在 `3u` 内都不相容，标记
   `incompatible`（装夹可能已变），只给待补原因/中央可续用范围，不把先前结论扩成
   全幅许可；更换装夹时应以新来件目录重新运行 `check`，不要复用旧报告。

## 随项目数据的独立复核结果（本环境实测）

| 状态 | 收敛阶(三点拟合) | N=128 rms 相对误差 | 帧反演 vs 参考 max 相对误差 | 未饱和像素最大预测误差 |
|---|---|---|---|---|
| cases/first | 1.93（相邻 1.84/2.02） | 5.71e-4 | 9.79e-4（0.098%） | 8.6e-5（u=0.009） |
| cases/second | 1.96（相邻 1.76/2.17） | 6.65e-4 | 3.28e-3（0.328%） | 1.35e-4（u=0.009） |

均满足收敛阶 ≥1.8、细网格相对位移误差 ≤2%、未饱和像素预测落在仪器区间内。

当班情景的结论由 `scenario` 自动产出并由 CTest 断言：立即放行 central 的
appearance-check（t=5 s 可先开工，两候选中央边界均达标）；唯一补拍应选
`left_detail`（11 s 可读、ΔI=0.003499≈29u、覆盖 x[0.166,0.178]/y[0.493,0.505]
敏感带，早于全幅 t=14 s 计划点 3 s）；`central_detail` 无区分度、`repeat_full`
20 s 超时且被大矩形平均到 0.006u。若补拍证实 edge_variant，全幅调整在行程内无解
（最小曲率违约约 1.38，主导为外缘 Cx 峰），全幅保持待复核并重装夹；若证实 smooth，
全幅曲率达标，按 `adjWholeSmooth` 的调整范围补偿焦差后即可赶上 full-registration。

