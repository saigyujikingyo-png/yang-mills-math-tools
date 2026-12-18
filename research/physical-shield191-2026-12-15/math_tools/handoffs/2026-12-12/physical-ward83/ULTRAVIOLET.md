# 十月同一构造的全应力紫外极限

取十月版本的紧连通非阿贝尔单群，\(g=\dim\mathfrak g\)。取其指定资金证明所用的 Wilson 族、任一所求阶次和同一加细所给的物理表、相及 OPE。记欧氏应力为 \(T_{ab}\)，\(\Theta=\sum_aT_{aa}\)，\(L(r)=\log(1/r)\)。以下插入总在分离位置。中心化可逐读者进行，也可对所有读者扣去同一固定真空值。

## 一组同时成立的短距式

固定任意有限个槽，在第 \(i\) 槽任选
\[
 r^4T_{ab}(rx),\qquad -r^4L(r)\Theta(rx).
\]
当 \(r\downarrow0\) 时，乘积的真空期望和任意固定阶对形状 \(x\) 的偏导，在任一分离紧集上，对混合表和**每一相一致**收敛到如下 Wick 场的乘积期望及相同偏导
\[
 \mathcal T_{ab}=-\sum_{c=1}^{g}\sum_j :F^c_{aj}F^c_{bj}:
                   +\delta_{ab}\mathcal O,\qquad
 \mathcal O=\tfrac14\sum_{c,i,j}:F^c_{ij}F^c_{ij}: .                    \tag{U1}
\]
其中 \(I_{ij}(x)=\delta_{ij}-2x_ix_j/|x|^2\)，
\[
 \langle F^c_{ab}(x) F^{c'}_{ij}(0)\rangle
 =\frac{\delta_{cc'}}{\pi^2|x|^4}(I_{ai}I_{bj}-I_{aj}I_{bi}).
\]
导数作用于 \(x\)，故每个物理位置导数另带一个 \(r\)。应力号由十月文档的平移壳方向固定。这里没有把物理场当成自由场，也没有给其接触延拓指定归一。

**同一见证。** [原提取](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L28-L48) 在第 43–47 行从同一次加细拿到 trace，再经 [Core.of_receipts](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/Core.lean#L38-L44) 写成较短的公开项。可以在投影前保留原项。更直接地，[Broad.trace 和 fromFunded](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean#L130-L166) 对这条 Run 上任意阶次、表及其 Final 都给出完整的 Trace.Target.Result。这里的全称限于原 Run。在使用共同 OPE 时仍取同时带 Core 的见证。

[Result.stress](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Endpoint.lean#L99-L108) 确保存在一套方案，并对它给出 [FieldComparison](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Endpoint.lean#L36-L57)。由 [Measures.reads](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Pith/Wall.lean#L13-L22)，在共同的四级商中，对所有充分小的 \(r>0\) 有
\[
 r^4T_{ab}=\kappa(r)P'_r\mathcal T_{ab}
        +\delta_{ab}\big(d(r)P'_r\mathcal O+e(r)\mathbf1\big).           \tag{U2}
\]
这里 standard4 是 [materialB C none](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Atlas/Pilot.lean#L17-L24)，[canonical_meter](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Chart/Auth.lean#L20-L25) 把它等同于 [torch 取负号](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/UVNext/FREE_STRESS_CERTIFICATE/Certificate.lean#L77-L111)。[stepField](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Atlas/Horns.lean#L12-L15) 由 [OScale](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Chart/Stage.lean#L50) 和 [square4](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Foundation/Dilate.lean#L66) 给出。核的 [normal](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Maxwell/PotentialKernel.lean#L18) 与 [bareCurl 逐项及标量核验](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Foundation/Constant.lean#L10-L51) 固定上面的 \(\pi\) 因子。

由 [对齐与真空](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Atlas/Purse.lean#L44-L46)、[Another.spun](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Atlas/Move.lean#L10-L12) 和 [所用单位关系](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Endpoint.lean#L132-L136)，\(P'_r\) 保单位及参考真空期望。对 (U2) 取混合表期望可见 \(e=r^4\langle\Theta\rangle_{\rm mix}/4\)，因为两种 Wick 场的参考期望为零，且 \(\mathcal T\) 无迹。[运行耦合](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Atlas/Sink.lean#L43-L58) 给 \(L(r)u(r)^2\to1/(2b_0)\)，其中 [斜率常数](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Chart/Nectar.lean#L60-L61) 正是 \(2b_0\)。故 FieldComparison.spinTwo 及 traced_O 给
\[
 \kappa\longrightarrow1,\qquad 4d=-2b_0u^2+O(u^4),\qquad -4L(r)d\longrightarrow1 .
\]

FieldComparison.positions 所指 [chores](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Atlas/Global.lean#L30-L33) 比较混合表与参考表的全部四级槽。其 [有限基](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Prom/Zoom/Boats.lean#L18-L19) 与 \(r\) 无关。给定有限个槽、导数阶数和紧集，取 \(m\) 充分大，使它们被 [半径 \(m+1\) 的窗口](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Climb/Cells.lean#L36-L41) 包含。先固定此 \(m\)，再令 \(r\) 小，误差至多为各固定基展开系数绝对和的乘积乘 [\(1/(m+1)\)](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/UV_STRESS/Rates.lean#L21-L25)。任意增大 \(m\) 即得全 \(r\downarrow0\) 的收敛。将 (U2) 代入，再用无迹性及上述系数极限，便得混合表的 (U1)。

**跨相。** [共同点 OPE](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/Core.lean#L46-L63) 取全部槽作簇、空旁观者和截断 3。前四级参考空间都仅由单位张成，详见[伴随一次不变量的消失](../../../../scalar/physical_field_buffer.md)及 [below](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/UVNext/FREE_STRESS_CERTIFICATE/Size.lean#L47)。共同 OPE 中这四级的一点项逐相相同。对固定物理应力和位置导数标签，总工程度 \(D=4n+j\) 的未缩放差至多 \(C r^{4-D-\epsilon}\)。这里 \(n\) 为槽数，\(j\) 为导数总阶，[各相共用的商和导数](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L136-L146) 保证先微分后应用 OPE 合法。缩放后即使有 \(n\) 个迹，误差也至多 \(Cr^{4-\epsilon}L(r)^n\)。只用零级截断也给收敛。逐相中心化多出的常数随相连续且一致有界，限式不变。此证明无需给随 \(r\) 变动的 \(P'_r\) 另设逐相范数假设。

## 真剪切的不变质量首项

写 \(d\sigma_\xi(s)\) 为[静止自旋二](../../../../scalar/ward_audit.md)在 \(T_{12}\) 上的正权，质量变量 \(s=m^2>0\)。采用 \(d^3p/((2\pi)^3 2\sqrt{s+|p|^2})\)。取 \(\xi\) 为任一相或原混合表。则
\[
 \begin{split}
 \int_{\mathbb R^3}\langle T_{12}(t,x)T_{12}(0)\rangle_\xi\,d^3x
       &\sim \frac{3g}{20\pi^2}t^{-5},\\
 \sigma_\xi((0,S])&\sim \frac{g}{480\pi^2}S^3,\\
 \int_{(0,S]}s^{-2}d\sigma_\xi(s)&\sim\frac{g}{160\pi^2}S .
 \end{split}                                                               \tag{U3}
\]
三式分别在 \(t\downarrow0\) 或 \(S\to\infty\) 时对读者一致。第一式在被积式前插入任一固定有界连续函数 \(A(x)\)，其 \(t^5\) 缩放极限乘 \(A(0)\)。空间非对角剪切 \(B=\sum_{i<j}b_{ij}T_{ij}\) 的 \(\bar B,B\) 配对还乘 \(\sum |b_{ij}|^2\)。

先给一个后文反复使用的远距界。逐相扣除本相的一点函数后，任意 \(q\) 阶应力导数的反射点范数平方满足
\[
 \sum_I\|\partial^q T_I(t/2)\Omega\|^2_{\rm OS}\le C_q t^{-6-2q}
 \qquad(t\ge1).                                                         \tag{U4}
\]
这里正时点表示有时间缓冲的向量，分量在镜面正交标架内计算。令 \(d\rho\) 为迹的标量质量谱，\(c\) 为非零光锥的 \(pppp\) 系数。[正谱与光锥分解](../../../../scalar/ward_audit.md) 给
\[
 \sup_\xi\bigg[c_\xi+\int_{(0,1]}s^{-2}(d\sigma_\xi+d\rho_\xi)\bigg]<\infty. \tag{U5}
\]
确切地，在空间动量 \(1\le |p|\le2\) 上，\(00,00\) 核以固定正系数看见这两个逆矩和光锥项。固定正时间的完整镜正点和由相空间紧性一致有界。取 \(E=\sqrt{s+|p|^2}\)，低质部分用 \(E^{4+2q}(d\sigma+d\rho)/s^2\) 乘 \(e^{-tE}d^3p/(2E)\) 控制极化总和，光锥同算。先保留 \(e^{-t|p|/2}\) 再抽出 \(C_q t^{-3-2q}\)，给 (U4)。高质部分由固定较短时距的同一范数指数压低。对混合表，(U4) 逐相中心化后积分，未中心化的非对角剪切或任意正阶导数自动没有真空项。

设 \(z=(t,x)\)。由 Wick 收缩，
\[
 \langle\mathcal T_{12}(z)\mathcal T_{12}(0)\rangle=
 \frac{2g}{\pi^4|z|^8}\left(1-2\frac{x_1^2+x_2^2}{|z|^2}
                          +8\frac{x_1^2x_2^2}{|z|^4}\right).
\]
在原表用 (U1) 得近零一致界 \(C|z|^{-8}\)，用 (U4) 及旋转得远端一致界 \(C|z|^{-6}\)。空间积分先缩放 \(x=ty\)，近端支配收敛，远端乘 \(t^5\) 消失。对权 \((1+|y|^2)^{-4}\) 的总积分为 \(\pi^2/8\)，括号内两种比的归一单项均值分别为 \(1/8\) 与 \(1/80\)，故括号平均为 \(3/5\)。不同空间剪切的交叉项由反射奇性积分为零。

同一积分在谱端等于 \(\int e^{-t\sqrt s}d\sigma(s)/(2\sqrt s)\)。可先以紧动量近似单位取到 \(p=0\)，类时低质部分由 (U5) 支配，剩余光锥项是 \(O(|p|^3)\)，故在原点取值合法。令 \(d\nu\) 为 \(d\sigma/(2\sqrt s)\) 由 \(m=\sqrt s\) 推前所得。任意读者列下，\(E^{-5}d\nu(Ey)\) 的拉普拉斯变换趋于 \(3g\,t^{-5}/(20\pi^2)\)。乘 \(e^{-y}\) 后，由 \(t=1/2\) 的界有紧性，变换唯一性给原极限 \(g y^4dy/(160\pi^2)\)。在 \([0,1]\) 上乘 \(2y\) 即得第二式。最后由 (U5) 和分部积分得第三式。正测度推论允许离散或奇异连续谱。

与[物理迹的不变质量式](../../../../scalar/physical_field_buffer.md)比较，\(\log^2 S\,\rho_\xi((0,S])/\sigma_\xi((0,S])\to10\)。对每个固定 \(\lambda>1\)，充分大 \(S\) 后每一相的剪切和迹都在 \((S,\lambda S]\) 中有质量。这个结论没有给 \(S\downarrow0\) 端任何绝对连续性。
