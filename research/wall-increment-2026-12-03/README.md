# 第十八轮独立复核　补墙后的线性增益与两时间相消

工具卡 `wall-increment`，2026 年 12 月 3 日。对应[主控固定版 46aea603](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/46aea603187b0430ede0b40428b01c5db8a96037/research/tilted-spectrum-2026-12-03/math_tools/handoffs/2026-12-03/tilted-spectrum/README.md)。本轮区分同一目标上先补完整反射墙、再加墙外旧词、最后加新词的三个正交增量。固定物理宽度已有可复算的自由场校准。原 Wilson 的读数限于两只小盒和一个格步。

## 数学接口

* [完整墙与边界修正](math_tools/handoffs/2026-12-03/wall-increment/MIRROR.md)给出有限路径上的恒等式。已给任意旧负半侧信息和两张完整站点墙。若目标 m 对空间反射 S 为奇，正侧表 G 的新增线性投影平方恰为其镜像差表 \(G-SG\) 对 m 的投影平方的一半。先加旧正侧 B 时先消去镜像旧列。对一般目标，交换两侧后取平均可保留奇差项，仍用原总分母。键心的辅助墙和只用原变量的条件传递分别计费。
* [真实端点的消元](math_tools/handoffs/2026-12-03/wall-increment/WILSON.md)以 \(\langle p,Pq\rangle=\langle Pp,q\rangle\) 联系两笔成本。对原真空目标 \(Pq\)，正侧等时 p 先入表，追加等时 q。两盒站点奇模按总量的共同工作下端为 **0.6746588327%**。辅助键心奇表容纳 π 后为 **0.0130942374%**。两种奇表均无零频。未将全局传播词 Pp 当作一侧可测的词。
* [共同系数](math_tools/handoffs/2026-12-03/wall-increment/GAIN.md)在原整线旧表 \(p,Pp\) 上重算，分母换为其预测残差平方。最弱 4³ π 模的交叉费占 70.75%。保留分母与投影的联系，七模最优线性增量共同下端为 **0.0195952715%**。只在 6³ 先消 π 时，三模可共用同一组固定的半径二旧词和新词系数，较真正最佳旧预测取回至少 **0.7398264258%**。乘数和子空间由公开端点事后选定。两盒全冻结方案仍未通过。
* [时间相消与斜轴](math_tools/handoffs/2026-12-03/wall-increment/TIME.md)从首试两条正移位矩阵推出整类组合的下端，含 \(Pq-q/2\)。另给两点反例，解释为何四列全表仍可失败。保留第三、第四列全部交叉。斜向谱支撑的应用依赖同一态及可匹配的词，强耦合数值不能搬给生产点。
* [固定物理宽度](math_tools/handoffs/2026-12-03/wall-increment/PHYSICAL.md)用同一目标的六个原配对读出墙外第二词的增量。取空间二差为旧词时，斜向谱支撑可将其中一项换成三个时间读数的上端。自由场对照有严格级数区间与五个格距的诊断。待验的是原 Wilson 同一物理布局的归一正下端及稠密源、晚时距的共同覆盖。

## 证据与反向检验

普通四维各向同性 SU(2)，β=2.299188，4³×224、6³×132。首试 48 链、验收 80 链，共 7168 帧。独立重建原 56 和 105 个尾端点，复出全部换基系数。两次各为名义 95% 工作事件，若合用按原共同风险为至少 93%，均依赖旧缝合梯、平衡与整链误差模型。没有新开链，未重跑旧梯。抽查原种子八条外链共 448 帧。新系数由同一组端点确定，未增加独立验收。

原始 [4 列与 3 列](math_tools/handoffs/2026-12-03/wall-increment/endpoints.json) 7 模分别通过 0、5 个。另一组[两点谱](math_tools/handoffs/2026-12-03/wall-increment/time_filter.py)说明即使两个移位各自严格为正，任意时间相消仍可能失败。[镜像检验](math_tools/handoffs/2026-12-03/wall-increment/mirror.py)覆盖 392 个含隐藏墙的核及 500 组周期读数，[独立检验](math_tools/handoffs/2026-12-03/wall-increment/independent.py)覆盖 1120 个非对角正转移、320 次四元数框架换元和三模卷积。检验只核实现。32 条 Lean 声明只涉及标量代数和有理预算，未形式化路径测度、外链误差或质量隙。

## 复算

解压后在包根运行。Python 3、NumPy 和 SciPy 用于读档与数值对照。Lean 版本见 [lean-toolchain](math_tools/handoffs/2026-12-03/wall-increment/lean-toolchain)，仅导入 Std。核对 70 个上游文件的 SHA256、三张冻结表和七份逐字节报告。第二条另跑上游主检查与原种子抽查，需 C++ 编译器及原始浮点环境。只在临时目录编译，不改原档。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/wall-increment/check.py --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/wall-increment/check.py --lean --upstream --sample --jobs 3
~~~

[公开原包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/46aea603187b0430ede0b40428b01c5db8a96037/research/tilted-spectrum-2026-12-03/wilson-tilted-spectrum-2026-12-03.zip) SHA256 为 `9e6c5399606796cda1be7f1ee106d84881d5505288d5a9501f6ac178e73bb6ca`。[本地输入清单](math_tools/handoffs/2026-12-03/wall-increment/inputs.json)逐项对应其内容。

## 参照与界限

[Qiu 附录 A](https://arxiv.org/html/2611.35889v1#A1)提供比较选态的思路。原文研究自旋系统，迁到 Wilson 时另需识别指定态。最小反查是[带半周期远缝的对照](math_tools/handoffs/2026-12-03/wall-increment/../corner-team/seed18-sources.md)。[Kazakov 与 Zheng §3.2](https://arxiv.org/pdf/2404.16925#page=20)用于辨别反射切口几何，辅助墙在本卡按四元数重新积分。[Hackett 与 Wagman](https://arxiv.org/pdf/2412.04444v3#page=4)仅借联合列与残差的比较方法，核查时另保留奇异 Gram 和非对角转移。没有采用外部的谱隙假设。

12 月 3 日复读项目两日来源缓存，摘要 2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd，与[主控外部扫描](math_tools/handoffs/2026-12-03/wall-increment/../corner-team/seed18-sources.md)一致。OpenAI math 3344da59、Anthropic formal-math 487d5598、DeepMind superhuman 9b620a92、AlphaProof Nexus 0647711a 沿用既有记录。本轮保留先冻结的输入、独立重算的例外方向和精确反例，没有新增可直接填补 Wilson 晚时下端的外部定理。
