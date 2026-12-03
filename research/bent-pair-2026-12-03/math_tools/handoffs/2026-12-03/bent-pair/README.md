# 两链接正比较与弯六边的跨起点费用

工具侧，2026 年 12 月 3 日 · [固定上游 9d53eebd](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9d53eebdbf4a835d32f7e9a837ef99b23e2861e2/research/propagated-inner-arms-2026-12-03/scalar/shear_loop_score.md) · [下载离线包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/bent-pair-2026-12-03)

本轮独立复核上游弯六边、长方盒和分母。原三步成立。保持 x、y、z 三向有符号和 \((2,-2,0)/\sqrt V\)，同边 Hessian 付 \(16\lambda^2\)。下列加强针对普通各向同性 SU(2) Wilson、半迹、\(\beta\ge2\)、各周期偶数至少四。先用有限圆原律，时间真空另在固定空间取极限。

| 可调用结论 | 适用范围和风险 |
|---|---|
| [两链接正比较](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/bent-pair-2026-12-03/research/bent-pair-2026-12-03/math_tools/handoffs/2026-12-03/bent-pair/PAIR.md)给 \(E(V_i\cdot V_j)\ge (I_2(\beta)/I_1(\beta))^2\)。z 边四个负交叉合计可从一阶上端扣 \(8\beta(I_2/I_1)^2\) | 切口插入与正补弧，任意正耦合。共点两条不同的横边。一般条件场不能逐点扣这项 |
| [环的径向方差与跨起点导数](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/bent-pair-2026-12-03/research/bent-pair-2026-12-03/math_tools/handoffs/2026-12-03/bent-pair/ROOT.md)把积分分部中的 3 换成 \(3(1+h)\)。两根跨起点边的混合项化为根面、弯六边和另一条六边的乘积 | 仅对路径外部条件化。两面不共边仍可共享作用面。长方盒先分方向再用凸性 |
| [同点与跨片分母](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/bent-pair-2026-12-03/research/bent-pair-2026-12-03/math_tools/handoffs/2026-12-03/bent-pair/COST.md)给 \(N<164,\ B<125\)，两把原试词均给 \(\mathcal R/289\)，完整物理量给 \(\mathcal R/250\) | 指定试词付 \(N+B\)，完整谱付 \(2B\)。三个下端不相加。保留同一 f 和原分母 |
| [同圆数表](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/bent-pair-2026-12-03/research/bent-pair-2026-12-03/math_tools/handoffs/2026-12-03/bent-pair/cost.json)给两档六层裸 M 的 \(W_1-W_3>4.96877314\cdot10^{-6},\ 4.31653384\cdot10^{-6}\) | 使用已偿付的两片条件方差。全链统计未参与该推导。尚无物理晚阶共同正响应 |

## 复算与反向检查

上游 50 文件 ZIP 的 SHA256 为 17b5df3bd756f9176fe84e3344b9665b0706ed2742d8205031fe793586f75557，单独解包复核 5 份报告及 14 条 Lean 标量。本包固定原 16 场、上游两份报告，4 份新报告独立生成。仅旧场检查使用 NumPy。Python 3.10 以上，Lean 4.32.0 可选。解压后在根运行

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/bent-pair/check.py --lean
~~~

- [spin](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/bent-pair-2026-12-03/research/bent-pair-2026-12-03/math_tools/handoffs/2026-12-03/bent-pair/spin.py)复算双次数角动量块、单项式 Haar 积分和首次触零式的数值对照。若误改生成元乘积的正号，零总自旋出现负值。
- [corner](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/bent-pair-2026-12-03/research/bent-pair-2026-12-03/math_tools/handoffs/2026-12-03/bent-pair/corner.py)从三种格盒完整面清单复算 576 个几何取向及 483 个有理导数。明确例子在一条轴上实际二阶费用为 0，错误合并给 4。
- [cost](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/bent-pair-2026-12-03/research/bent-pair-2026-12-03/math_tools/handoffs/2026-12-03/bent-pair/cost.py)对旧、新上界分别以 2960 个闭区间和解析尾段复算。每把按 \(N,B,N+B,2B\) 排列。主稿 24 个指定点列上端在向上取整后均复出。Lean 28 条只核实标量算术。
- [fields](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/bent-pair-2026-12-03/research/bent-pair-2026-12-03/math_tools/handoffs/2026-12-03/bent-pair/fields.py)用复矩阵重放 \(12^3\times6,\ \beta=2.299188\) 的 8 条旧链、16 个场、96 个时间中心。时间弯六边、对边乘积和时间面共 24 个逐链数均与原档吻合。空间 z 跨向钉内积为 \(0.421845056\pm0.000926622\)，根混合项为 \(0.111372667\pm0.000805461\)。取整链一标准误，只检查方向和实现，未开新链。

## 衔接与来源

后续可把两链接下界用于同一切口的负交叉项。对带源插入须先检查补弧正性，建议从正反射平方开始。仍须为同一传播态证明 \(\mathcal R\) 具有合适的相对下界，或换用实际覆盖慢谱的增长词族。

本轮重读 12 月 3 日的 11 组来源索引，沿用公开核验仓 319ecd52、OpenAI 数学 3344da59、Anthropic formal-math 487d5598 与 DeepMind Superhuman 9b620a92。外部参考限于 [NIST 级数与方程](https://dlmf.nist.gov/10.25)、[递推](https://dlmf.nist.gov/10.29)、[Fourier 展开](https://dlmf.nist.gov/10.35)以及 [Lüscher 正转移](https://bib-pubdb1.desy.de/record/396349)。[有限 N 格点 bootstrap](https://arxiv.org/abs/2404.16925)和[直接及间接环方程](https://arxiv.org/abs/2601.04316)提供按环与方向组织约束的对照。这里的两链接比较与跨起点估计有独立推导，未假定非阿贝尔 Griffiths 相关不等式，也未认定为文献首创。
