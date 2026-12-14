# 三个普通时长即可给绝对半缝上端

沿用 [WILSON (8)–(9)](WILSON.md)，\(c=1/4000000\)。固定同一空间，三次普通读数为
\[
 Z_0=Z(t),\quad Z_1=Z(5t/4),\quad Z_2=Z(3t/2),\qquad Z(s)=e^{as}K(s).
\]
这里 \(a\) 是该空间在公共体积减法下的首指数。无须读出 \(a\)。直接算
\[
 Q= Z_0-Z_1^2/Z_2,\qquad U=Q(Z_1/Z_2)^4,\qquad
 R=\max\{4,(4U)^{1/3}\},\qquad
 B=\max\{4,(R^2(1+\log R)/10000)^{1/3}\}.
\]
对任意平移，包括半缝，有
\[
 \boxed{\quad
 0\le Z(t)-\Re Z_\theta(t)
 \le 2 e^{at}M(t)
 \le 2\,\frac{288B}{c^2}\,Q .
 \quad}                                                            \tag{11}
\]
这是同空间缩短时间窗的版本。与 [原来的 \(t,3t/2,2t\)](../physical-flataudit103/README.md) 可各算一次，取更好的绝对界。使用该页两节点六项判据时，可把每一盒的 \(C_* B_n\) 换成本页 \(288 B Q/c^2\)，保留六项原权，右端相应为 \(9259/20000\)。其余原前提不变，未验证原 Wilson 读数达到门槛。

## 1　首根乘子的处理

置 \(K_i\) 对应三时长，\(h=K_1/K_2\ge1,\ \eta=h^2,\ \lambda_j=\eta e^{-tw_j/2}\)。逐项有
\[
 e^{-at}Q=\sum_j e^{-tw_j}(1-\sqrt{\lambda_j})^2,\qquad
 U=(e^{-at}Q)h^4\ \ge \eta^2(1-\sqrt{\eta})^2 .
\]
第二式仅在最后一步保留一份真空，故 \(\eta\le R\)。因为 \(\eta\ge4\) 时最后一项至少是 \(\eta^3/4\)。\(U\) 正好消掉首指数，\(Q\) 则保留原 \(e^{at}\) 以便跨盒望远镜。也可用 \(R'=\min(R,Z_1^2/Z_2^{5/3})\ge\eta\)，第二个上端等于 \(\eta K_2^{1/3}\)。

## 2　大根费用与短时间窗

在 (9) 的低根项用
\((1-\lambda)^2\le (1+\sqrt B)^2(1-\sqrt\lambda)^2\)。
在高根项用 \(\lambda\le\eta\) 及
\[
 \frac{(\lambda-1)(\eta+\lambda)}{\eta}
 \le 2\lambda
 \le \frac{2R^2}{B(\sqrt B-1)^2}\ e^{-tw}(1-\sqrt\lambda)^2 .
\]
两组根不交，故对任何 \(B\ge2\) 可用系数
\[
 C_{B,R}=\max\left\{\frac{128}{c^2}(1+\sqrt B)^2,\ 
        \frac{32 b_B R^2}{c B(\sqrt B-1)^2}\right\},\qquad
 e^{at}M(t)\le C_{B,R}Q .                                           \tag{12}
\]
取页首 \(B\)，有 \(4\le B\le4R,\ b_B\le240(1+\log R)\)，后者由 \(b_B=10+9\log(576 B^2/c)\) 直接得。第一项至多 \(288B/c^2\)。第二项至多
\(128\cdot240\cdot10000 B/c\le288B/c^2\)，得到 (11)。

单独用 (8) 换窗时，直接比值给 \(C_0(1+\sqrt\eta)^2\)，随 \(\eta\) 线性增大。(12) 已知 \(\eta\) 时可取 \(R=\eta\)，只按 \(O((\eta^2(1+\log\eta))^{1/3})\) 增大。只用三次 \(Z\) 时应以实际算出的 \(R\) 计费。

## 3　一个可分辨的对照

取 [WILSON §4](WILSON.md) 那样的单真空加位移扩散圆直和，份数改为 \(\lfloor e^{2L}\rfloor\)，用 \(t=1,\ a=0\)。此时 \(K(s)=1+\lfloor e^{2L}\rfloor e^{-sL}(1+2\sum_{m\ge1}e^{-sLm^2})\)，
\[
 M(1)\to 2,\qquad
 1-\frac{K(3/2)^2}{K(1)K(2)}\longrightarrow\tfrac12,\qquad
 Q/K(1)\sim e^{-L/2},\qquad U\sim e^{3L/2}.
\]
故 (11) 的上端除 \(Z(1)\) 仅为 \(O(L^{1/3}e^{-L/6})\)，直接用 (8) 换短窗得到的比例上端仍是常数量级。这个例子保留整标记和逐点非负热核，说明新的三读数界可在原中心差失效时检出相对小量。其绝对动量热迹趋二，不能据此声称绝对上端也趋零。
