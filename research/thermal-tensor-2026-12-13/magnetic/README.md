# 磁面、张量价格和协变旋转

分析侧第三阶段，2026 年 12 月 13 日。普通各向同性 Wilson，正维紧矩阵李群，
固定忠实酉表示。这里给出**研究推导与有限核验**。短距的证明不使用正质量间隙假设。
未证明指定连续相的正质量间隙，未新增四维生产统计。

## 最主要的结论

在偶周期、三空间体积 \(V\) 的一只真圆上每 \(r\) 格取一张片，
共 \(n\) 张。令 \(x_i\) 为这些片任意给定的欧氏位置，
\(\mathcal L=\sum_i\|x_i-x_{i+1}\|\) 含闭合一段。
每张片只读同一种规范不变的磁面表，每位置可压成一位，也可读整片。
每个共享指标按触及位置的凸包平均宽度乘其对数维数计费。

**在 [WIDTH (W1)–(W3)](WIDTH.md) 的短距尺寸下**，固定总变差精度小于一，
所有实有符号网络的价格至少 \(c(V/r^3)\mathcal L\)。
使用原半弧正核的有限求积，非负网络价格至多
\[
 \mathcal L\log\left\lceil
     16n^2K_{r-1}^2 K_{2r}/\varepsilon^2
                         \right\rceil,\qquad r\ge2 .
\]
\(K_j=\operatorname{Tr}T^j\) 使用同一空间、首根归一的转移。
若另采用[第 62 轮 (106)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12/math_tools/handoffs/2026-12-12/variance62/THIN.md)，
在对应尺寸、\(r\to\infty\)、\(\log n=O(V/r^3)\) 下，两端同阶。
这也给相隔 \(r\) 的两片所需的共同信息加剩余条件信息的同阶界。
不使用 (106)，仍保留独立下端和按真实热迹计的上端。

可取 \(1\le r\le\beta^{1/8-\delta}\)，固定 \(0<\delta<1/8\)，
辅助尺度 \(t=\lceil\beta^{\delta/4}\rceil\)，每个周期至少 \(10rt\)，
\(\log(2+\beta)=O(\max_i L_i)\)。常数可依赖群、表示、精度和固定指数。
这不是物理长度下的报告。沿项目的对数裸轨道，
\(a_{\rm lat}r\) 趋零，[主控第 97 轮的物理读数](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/eae00aba0424af54cbf105bd3c5993a643361627/research/physical-positive97-2026-12-13/math_tools/handoffs/2026-12-13/physical-positive97/README.md) 则在宏观距离。
上端中用到的热迹仍需原作用支付，不能据此消去热迹。

## 读法与反查

| 入口 | 作用和可推翻的误用 |
|---|---|
| [MAGNETIC](MAGNETIC.md) | 积分全部时间链接后仍可识别径向配对。逐片任意规变不影响结论。不能把近层留住时的换号代价当成理想五端亲和度上端。 |
| [FOURIER](FOURIER.md) 和 [PACKET](PACKET.md) | 离散 Maxwell 投影只用来给有限维高斯测试，主体是原链接的条件 Haar 双射。包括可控的坏面、未知边界和重算框架。 |
| [INFORMATION](INFORMATION.md) | 双侧截掉绝对边缘的尖峰，再查有符号秩。真实两张中间片和单边正求积给正生成上端。 |
| [WIDTH](WIDTH.md) 和 [ADDITION](ADDITION.md) | 在完整时间圈上计不同切割。多种网络相加时，每一项可用不同的切割，保留系数放大量。 |
| [BRACKET](BRACKET.md) | 李括号读数在 \(U(1)\) 恒零，非阿贝尔连通群仍有同阶下端。三种独立无质量颜色模拟同一标定。 |
| [ELECTRIC](ELECTRIC.md) 和 [FLAT](FLAT.md) | 从二维旋转恒等式到真实电层。在同一真磁权上要保留联合 Gram。平坦常数方向的最小二阶代价在二维有对数节省，在三维没有。 |

上一阶段见 [热谱张量](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/3c08efe850cf5df22933fcb324a3ac000b31f617/research/thermal-tensor-2026-12-13) 与 [条件重生](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/6cfb189554f76fca40782f387f4d6928fecaac57/research/thermal-tensor-2026-12-13/conditional)。
独立卡片见 [CARDS](CARDS.md)。[SOURCES](SOURCES.md) 标出公开数学稿、Lean 声明和外部参考的适用范围。
这里没有引用未公开的推理过程。

## 解压核验

在包内运行，Python 3.11 以上标准库，保留断言，默认只读。

~~~sh
python3 -B check.py --quick
python3 -B check.py
~~~

* [proof.py](proof.py) 用整数和分数核消矩、尺度余量、16,369 个切割、3,125 个共线放置及
  \(SU(2)\) 李括号的中位数。后者在 \([3.356693980033,3.356693980034]\)。
* [incidence.py](incidence.py) 在边长 2 至 6 的方盒，核离散相对边界条件、\(d^2=0\)
  及四元数有限群原链接的逐根可逆换元。
* [angular.py](angular.py) 核 \(S^3\) 电得分矩至 80 次 Taylor 系数及 4,032 个签名预算。
* [ward.py](ward.py) 在 140 个非交换有理矩阵词上复核 (E1)，
  漏掉平行运输时全部失败，另解 10 个有限双调和逆。
* [quadrature.py](quadrature.py) 检验 120 个环和 36 个中片模型的正求积与完整归一。
* [frame.py](frame.py) 在连续 \(U(1)\) 和 \(SU(2)\) 的固定平滑场上检验 Taylor 方向，
  实际逆序与误用负平移。它含浮点量，不作严格区间证明。
  快速模式只跳过此项。核验环境 Python 3.12.3，不同数学库可能有末位差别。

所有一般分析均为手工推导。程序没有证明所有群、所有格或无限极限。
