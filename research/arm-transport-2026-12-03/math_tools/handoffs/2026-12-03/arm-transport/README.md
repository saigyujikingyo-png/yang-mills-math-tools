# Wilson 普通双圆的换接、四分支和路径运输

资料侧，2026 年 12 月 3 日。复核[主控 net-orbit 固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e6ab2e4c43456717d80861120f9b2c5d53270356/research/net-orbit-2026-12-03/math_tools/handoffs/2026-12-03/net-orbit/README.md)，合用[工具侧有序积分](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/61c649f266e66a9b91fba96acd4a9673c712f081/research/seam-motion-2026-12-03/math_tools/handoffs/2026-12-03/seam-motion/COLOUR.md)。**本轮获得有限格换接限制与可复算的实场对照，原粗格扩盒净门槛仍未通过。**

|问题|本轮结果|适用边界|
|---|---|---|
|[固定其余坐标，直接换接](SEAM.md)|普通和交叉接法互为检验量，树指数和棋盘指数都翻倍。粗格全保留单缝小于 $10^{-209}$。积分一个棋色并合用末邻点消元后，单、双缝分别小于 $9.03\,10^{-19},8.15\,10^{-37}$|双缝配分比正好为 1。低接受率不能解释成低纯度|
|[完整同起点四分支](WORK.md)|给出端片条件路径的 Barker 后验、任意有限深上界、相邻权方向的最小平方成本。两处内缝等距插值有 $\sum (1-\mathcal A_i)\le 3\beta V/K$|内层若不混合仍保守。上界的有效性有赖普通双圆本身处于平衡|
|[改变所保留的场](OBSTRUCTION.md)|能在同一轨迹上解析消去一色换接噪声。固定耦合时，指定共键线性插值及局域热浴即使这样消元，若 $K=o(V)$，路径亲和度仍一致趋零。预定的不等距网格和每层多遍更新仍受末式限制|体积必要阶的常数很小。没有排除别的运输映射或更充分的条件消元|
|[第 265 阶段实场回溯](MEASURE.md)|从种子还原 24 份完整双圆，重复生成 394 条路径。到 1024 层同根四分支的净均值 .986545，目标 .0611654。另两根到 32768 层出现一次换标|后一组只作探索。未取得生产点纯度下端、共同物理尺度或指定真空质量隙|

## 两张工具卡

* [双向棋盘与四分支](card.json)对应 `wilson-arm-transport`。上界用于淘汰固定坐标的换接方案。继续推进需要改变路径状态或切口表示。
* [路径费用和必要层数](work-card.json)对应 `wilson-arm-work`。下一步在同一四端上验证正逆扫的方向费用，或者将局部可逆预配准包含在两个方向的似然比中。只提高清扫次数，仍须核对切换层数。

[同行方法与外部扫描](SOURCES.md)记录同期工作及迁移条件。[有理和有限模型](audit.py)含两套棋盘上界、10000 个四标签结果、两态半臂对照及 5760 条有向路径。64 组非可逆对照若用同一正扫代替伴随，路径亲和度全部改变。[Lean](Transport.lean)只核验 18 项标量恒等式，测度论、体积必要阶和 Wilson 路径论证由正文给出。

## 复算

从工作区或离线包根目录运行。默认读入 [47 份源文件及输入散列](inputs.sha256)和 [394 行](paths.csv)，不生成持久临时文件。工作树另可加 `--original` 回读原 72 个条件库，离线包不带这些大库。完整热圆的种子重建不依赖大库。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/arm-transport/check.py --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/arm-transport/check.py --replay --jobs 7
~~~

依赖 Python 3、NumPy、SciPy、Lean 4.32.0。重放使用 G++ 13.3、原 `-O3 -march=native -std=c++17`，数值库、伪随机分布及硬件可能影响逐字节结果。`--replay --maximum 16` 可作短检查。完整重建在临时目录编译，先比 24 个原锚片与 24 个完整场的 SHA256，再用独立四元数实现核单层，最后逐字节比路径表。主控上游包 SHA256 为 `fe778b0823709db985624a037f17ec23915f4710dae4d4ee79aeccfb9681c9a1`，42 个文件和本地一致。
