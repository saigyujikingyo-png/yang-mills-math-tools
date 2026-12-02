# 从 57 个位移到原 Wilson 环及首返候选

项目根目录下运行以下命令。统一复核器重算 CSV、三批回放的摘要、严格几何与谱对照、有理 Wilson 环行、逐环围界和主控回传的第 28 次原矩精度。精确项逐项核对。浮点链均值与跨平台统计量按相对容差比对。[工具卡](../../../CARD-spatial57-return.md) · [推导](../../../../scalar/shear_displaced_result.md) · [结果摘要](results.json)

~~~sh
python3 -B math_tools/tool.py show spatial57-return
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-02/spatial57-return/verify.py
lean -DwarningAsError=true math_tools/frontier_2026/Spatial57Return.lean
~~~

原来的 57 个非零位移逐行列出 \(z,w,C_0(0),C_0(z),C_3(w),C_3(w+z),C_3(w-z)\)、差、误差和有理尺规。每个误差由整条链平均得到。完整 32×800 的表与奇通道验收分开记录。新三批文件还包含每条链的 64 个位置在时距 0、2、3、4 的读数及逐帧重放最大误差。[57 项读数](pairs57.csv) · [中点训练档](displaced-midpoint.json) · [单尺规确认档](displaced-confirmation.json) · [每位置尺规验收档](displaced-target.json) · [原 Wilson 环系数](even-odd-loops.json.gz)

以下命令从已冻结的链均值读入，最后一条示例重用本次统计输入。对于新的格距或体积，应输入它自己的第三真空矩界和谱端区间，并保持物理时步与源的归一一致。输入确定性界时，筛选结果具有同样的确定性。

~~~sh
python3 -B -m scalar.shear_displaced_scores --table /tmp/pairs57-recomputed.csv
python3 -B -m scalar.shear_displaced_cert
python3 -B -m scalar.shear_displaced_loop_row --verify math_tools/handoffs/2026-12-02/spatial57-return/even-odd-loops.json.gz --bounds
python3 -B -m scalar.shear_edge_moment_screen
python3 -B -m scalar.shear_edge_precision
python3 -B -m scalar.shear_odd_sheet_ceiling --held math_tools/handoffs/2026-12-02/spatial57-return
python3 -B -m scalar.shear_cross_fifth
python3 -B -m scalar.shear_cross_fifth --verify-linear-row math_tools/handoffs/2026-12-02/spatial57-return/cross5-linear-loops.json.gz
python3 -B -m scalar.shear_edge_moment_screen --q 0.75 0.80 0.81 --c3-upper 423945025/410787848442 --edge-upper 0.803729
~~~

各档从种子完整重放的方法如下。它们分别生成 1024、4608、3072 个外场，核对每帧六个裸读数和三个条件读数。编译配置与原机不同时可比较链均值和归档误差。统一复核器只消费归档，重放使用 CPU 与 C++17 编译器。

~~~sh
python3 -B -m scalar.shear_displaced_replay --ensemble midpoint --chains 16 --frames 64 --output /tmp/spatial57-midpoint.json
python3 -B -m scalar.shear_displaced_replay --ensemble confirmation --chains 24 --frames 192 --output /tmp/spatial57-confirmation.json
python3 -B -m scalar.shear_displaced_replay --ensemble target --chains 32 --frames 96 --output /tmp/spatial57-target.json
python3 -B -m scalar.shear_displaced_replay --ensemble midpoint --chains 16 --frames 48 --lags 0 1 2 4 5 --output /tmp/spatial57-cross5-train.json
python3 -B -m scalar.shear_displaced_replay --ensemble confirmation --chains 24 --frames 96 --lags 0 1 2 4 5 --output /tmp/spatial57-cross5-test.json
~~~

每条有理尺规在验收前冻结。三类种子档之间独立，同一档裁出的前缀彼此重叠。32×96 档是 32×800 档的前缀，所以奇偶合并检验只用两类尺规均未见过的后 16 条。95% 工作下端以整链模型为条件。主控对这两个全部试词空间的联合复核给工作上端 \(3.4167\times10^{-7}\)。第五距额外回放 16×48 及 24×96 的中点、确认档前缀，核对每帧六项裸读数和四项条件读数，分别训练与验收同一把第五距尺规。逐环确定性围界使用真实 Wilson 条件律。Lean 覆盖五条代数推论，含同位第五距重叠试词的条件协方差扣除。正转移及 Wilson 作用的证明见正文。[第五距训练](cross5-train.json) · [第五距验收](cross5-test.json) · [166 项原环目标](cross5-linear-loops.json.gz)
