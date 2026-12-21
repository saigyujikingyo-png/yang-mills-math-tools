# WS470–490 · 有限温度与平行空间响应

2026-12-21 · **数学工作稿，含条件推论。物理质量间隙仍开放。**

[正文](Wilson_Ward_20261221.md) · [上一轮假设与推导](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/52e4ef479be4807e06b5f21ddcdd66ec321d09bb/research/wilson-filling-2026-12-21) · [正文和复算固定快照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/4902d25685fe8b1b8a28d1a872a3dfed678f65aa/research/wilson-ward-2026-12-21)

本轮检验（433）经（463）后幸存的平坦空间传递。把实际构型导数费用与逐行规范约束能强制的最低费用分开。前者有对数下界，后者在四维大盒内的径向权下有匹配的对数上界。当前允许的预算为 $\beta$ 量级。单靠逐行容量无法导出所需矛盾。

## 阅读顺序与使用范围

| 研究问题 | 工作稿位置 | 依赖和边界 |
|---|---|---|
| 热涨落怎样限制逐行 Ward 下界 | [HC](Ward_capacity.md) 与 [HK](Ward_compact.md) | 增长空间和固定空间分开。最小行只满足线性约束，不能当作完整 Hessian |
| 固定窗口的平坦性怎样延长 | [正文第 3 节](Wilson_Ward_20261221.md) | 基于（474）局部作用预算，得到（479）增长窗口。用前稿由真实源推出（474）时需要全格限序、（V3）、（V11）、体积增长界及同一费用比较 |
| 多个方向的费用能否相加 | [HS](Ward_symmetric.md) 和 [HA](Ward_axis.md) | 对称 Hessian、欧氏边中点距离、有序边对。纯空间距离与折叠时间权不同。平坦 Fourier 核只作线性锐性对照 |
| 单路径或自适应正权是否保持颜色相干 | [HT](Ward_transport.md) | 远距端点有界重数，辅助变量不改变 Wilson 边际。正权需计选路导数。（HT10）另需固定正光滑规范不变模板和增长假设。未涵盖任意带符号和 |
| 信号能否只在一个空间轴 | [HX](Ward_transverse.md) | 一张共用基本面的三阶混合项，真实源外方程与 Hessian 转置。第（488）式要求每条横轴至少有 $c/\beta$ 份额，仍允许其极限为零 |
| 上轮的非中心环绕为何要单列 | [WT](Ward_toron.md) 和 [WR](Ward_shrinking.md) | 仅固定空间。相同平坦端片及指定限序给出（490）。不同平坦端片仅有固定角偏离的占比约束。常数不随空间扩盒统一 |

**独立复查优先项。** 先对照（475）–（479）的截取半径、共同标量系数和例外根测度，再核查（HS6）交换路径、（HX8）异边导数的二次分部、（WR3）移动禁区范数和（WR8）逐级恢复同端分母。下一判否对象是（HC3）中真实响应的正交剩余，或（449）中有符号传播与（485）之间的比较。还需单独检查（426）的超低谱分支。

## 复算

本轮在 Python 3.12.16、NumPy 2.3.5、SciPy 1.17.0 环境中执行。当前目录下可用

~~~bash
export OPENBLAS_NUM_THREADS=1
for script in verify_ward_*.py
do
  python3 -B "$script" || exit 1
done
~~~

| 脚本 | 实际核对 |
|---|---|
| [verify_ward_gate.py](verify_ward_gate.py) | 480 次最短路与穷举、1920 次相邻差、60 次平台测试及 500 组平坦标架混合导数 |
| [verify_ward_capacity.py](verify_ward_capacity.py) | 2000 组三面退化及 Hardy 算子核对、27 次整圈切面旋转 |
| [verify_ward_symmetric.py](verify_ward_symmetric.py) | 128 组角积分、256 组 Fourier 乘子、160 阶周期积分的方向渐近对照 |
| [verify_ward_transport.py](verify_ward_transport.py) | 300 组辅助观测、36 组三球矩、14 个互斥时间壳及 500 组两面角度包含 |
| [verify_ward_transverse.py](verify_ward_transverse.py) | 任意背景和平坦特例各 180 组，最大混合导数误差低于 $2.52\cdot10^{-9}$ |
| [verify_ward_toron.py](verify_ward_toron.py) | 8 组高斯首函数积分、4 组固定空间协变旋度谱和扭角代价比较 |

以上是恒等式、有限估计和常数的检查。没有对物理角带进行后验模拟，没有将整个论证形式化，也没有获得外部同行审稿。

## 针对同一传递问题的回查记录

沿用[仓库入口](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c405a2a3e3aa0c7f2a4576520ba44f5e3c173ab3/AGENTS.md)及[整合分支](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/539aeb5cf4480bf82a47393fb4cbb0ee3328f478/research/convergence-airy-gccr-20261206)的条件分层。五项按实质障碍记录，原论文提供方法参照，新的后验权估计在本稿中单独证明。沿用[前稿公开版本及范围卡](../wilson-filling-2026-12-21/README.md)中 OpenAI、Anthropic、Google DeepMind 与社区的复核边界。各家发布目录不作数学定理输入，也不另计回合。

| 编号与障碍 | 公开材料及所读机制 | 回到原问题后的结果与剩余障碍 |
|---|---|---|
| WH1　时间权与径向权的有效电阻混淆，HF10 丢掉颜色夹角 | [Lyons–Peres](https://www.stat.berkeley.edu/~aldous/206-SNET/Papers/lyons_peres.pdf) 的切集和流量原则，[图联络 Laplacian](https://doi.org/10.1137/120875338) 引言中的向量赋值代价 | HC2–3 给出完整有色逐行极小，HC7–11 用直线流求上界。热样本可能近共轴，须再处理逆矩 |
| WH2　单面总留一色，直接对两分量取逆平方可能发散 | [流形子流形 Hardy 估计](https://arxiv.org/abs/2009.09478) 摘要中的余维依赖，回查 HC 的双球坐标 | 三个有序环固定最长轴，余下两个横向投影共同形成余维四奇点，在原 Gibbs 权下重算散度。HC6、HK8 只压逐行最小值，真实矩阵仍有正交剩余 |
| WH3　固定程极限不能直接增长半径 | [图的内蕴度量](https://arxiv.org/pdf/2308.12665) 路径长度定义，[Dirichlet 型内蕴度量](https://doi.org/10.1016/j.jfa.2014.02.008) 的构造视角 | （475）引入带可变半径的最短路，在有限格逐项支付构型导数，先合并同一电面的带符号块。（479）接到 HS6。全格局部作用输入仍不可省略 |
| WH4　普通闭路周长律不能直接控制携带真实响应的开放路径 | [Wilson 环周长上界](https://doi.org/10.1016/0370-2693(82)90815-2) 摘要的长度机制，另核对[三维中心圆群结果](https://arxiv.org/abs/2602.00436)的群和维数限制 | HT 用不共面原边与条件辅助观测重建收缩，并独立支付两端变化，得（483）–（485）。HX 再用电面混合块处理端点方向。对任意符号矩阵传播仍缺比较 |
| WH5　局部平坦不确定有限空间的整圈扭角 | [van Baal 小体积展开](https://www.lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/NPB307_274.pdf) 有效 Hamiltonian 讨论，参照常模与非零模的分离 | WT 直接对真实格上的整片核计算局部高斯首值、扭角和和禁区范数，WR 逐级缩小禁区。固定空间下得到（490），仍宽于 HF12 热尺度 |
