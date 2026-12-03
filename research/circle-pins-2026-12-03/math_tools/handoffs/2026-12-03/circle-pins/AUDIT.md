# 四词、字符和三种时间的独立核查

以 [GRAM](../thermal-return/GRAM.md)、[CHORD](../thermal-return/CHORD.md) 和 [AFFINITY](../thermal-return/AFFINITY.md) 的编号为准。下列核查没有发现需要改变阈值的系数错误。上游的分离场矩、稠密性和指定支撑相条件仍须保留。

## GRAM (4)

代入 $B=A_y^* A_x$ 时，$U_z B^* U_z^{-1} B$ 的四个位置按书写顺序为 $x+z,y+z,y,x$。整体减 $y$，令 $u=x-y$，于是集合为 $u+z,z,0,u$。两个长空弧各为 $h=N/2-2r$，总宽 $2h+4r=N$。字符相同的指示由独立 $w,w'$ 给出的非负平方上控，$z=w-w'$ 独立于 $u$。在每个轴，三种差各自最大点质量至多 $1/M$，只在轴与轴之间相乘。粗网步长从一改为固定 $s$ 只改变场矩常数。若强令 $z=-u$，每次都有一个重合，原小球概率的三次幂结论会失效。

反射估计要先选使 0 远离其余三词的轴，再把八阶差拆成两个前缀的差。保留下来的四阶差用于空弧。时间上的正分离保证空间相碰时仍可用原场矩。上端为平移平均后取绝对值或再用三角不等式，不能声称每个 $z$ 的四点迹为正。

## CHORD (10)

对每个外热行，令 $r_i=\sum_j\nu_{ij}$，$s_i=\sum_j\nu_{ij}e^{-am\omega}$。行内中点至多 $\sqrt{r_i s_i}$。代入 $r_i=p_i a_i,\ s_i=\sqrt{u_i}\,l_i$ 后恰为
$(p_i a_i^2)^{1/4}(p_i u_i)^{1/4} l_i^{1/2}$。两次 Hölder 依次为 $(4,4,2)$ 和 $(4,2,4)$，所以
$D_{\rm corr}(m/2)^4\le\mathcal F\mathcal K\mathcal B$。这里 $D_{\rm corr}$ 是增加空弧的读数，区别于三圆的 $D$。若 $m$ 为奇数，$m/2$ 只作谱插值，取偶 $m$ 才直接读格点矩。对能差 $\omega\le E$ 四次方只多 $e^{2amE}=e^{atE}$，包括负能差。删标签的代价只在固定时距扣。

## AFFINITY (18)

$b=(N-t)/2,\ u_i=\sqrt{\gamma_t(i)/\gamma_N(i)}$。因 $u_j/u_i=e^{ab\omega}$，有 $\phi_i-e^{-ab\omega}\phi_j=1-e^{-ab\omega}$，其中 $\phi_i=1-Hu_i$。$\sum_i\gamma_N(i)\phi_i^2=1-H^2$。第二项逐点拆为

$$
 \nu_{ij}e^{-ab\omega}
 =\sqrt{\gamma_N(j)}e^{at\omega/2}
 \lambda_i^{N/2-2r}|A_{ji}|^2/\sqrt{Z_N}.
$$

左侧 $\lambda_i,\lambda_j$ 的幂分别为 $N/2+t/2-2r$ 和 $(N-t)/2$。先限正带再上控指数，放开其余非负项后才是保留矩阵的对角。$D=o(1)$ 用来消去乘 $\sqrt{\mathcal F}$ 的那项，不能由 $D(Q^{-2}+\delta)^{3/2}$ 的幂次自行代替。真实中央端片只用于[精确相对熵分解](PINS.md)，没有把旧的两副本交换当作此处的端片律。

## 一段已付的原场上界

沿用[已有强耦合整谱证书](../adaptive-seed/GROWTH.md)，$\beta\le3/5$，$\kappa=.03017$。固定格距，在 $N^3$ 取偶 $t\ge146$、$2t\le N$，令 $L=\lfloor(44t-22)/25\rfloor,\ k=\lfloor(25L+22)/44\rfloor$。有 $L\ge256,\ L\ge t,\ t-1\le k\le t$。上游给 $L^3$ 空间在 $k$ 步的总激发赔率至多 $e^{-\kappa k}$，在 $L$ 步至多 $e^{-\kappa L}$。

保持 $k,L$ 不动，每步沿一根未扩大轴从 $L$ 增至 $N$。令 $s=L/k>1.7$，$w_0$ 是当前 $k$ 步首热权。新权满足
$(w'_0)^{s-1}\ge\sum (w'_i)^s\ge w_0^{sN/L}$，见[逐轴证明](../pressure-tail/STRONG.md)。三次扩大后再冷却至 $t$。将目标空间主本征值归一为一，得

$$
 \log Z_t\le\Lambda=15(N/t)^3 e^{-\kappa(t-1)},\qquad Z_N-1\le e^{-\kappa N}.
$$

第二条直接对目标边长 $N$ 用原证书。由归一迹单调和真空平移不变，

$$
 X\le e^\Lambda,\qquad D\le1-Z_N/Z_t\le1-e^{-\Lambda},\qquad
 \delta\le2e^{-\kappa N}.                                              \tag{9}
$$

若 $t=C\log N+O(1)$ 且 $C\ge3/\kappa$，临界也有 $\Lambda=O((\log N)^{-3})$。固定格步的单移下，$D(N^{-2}+\delta)^{3/2}=O(N^{-C\kappa}(\log N)^{-3})$。这扩大了上游绕管例的可检查耦合区间，不强于已有的强耦合格点隙。**固定格距的区间不涵盖真实弱裸耦合的细化。**

## 尚未验证的部分

同层不同外周期的实际裸耦合需要另付校准误差。本文未将不同周期的 $\beta$ 设成同值，所有辅助时间圆在当前空间用该次实际裸端点。没有由固定 $P_{\rm box}$ 的收敛推导出跨周期 $o(1)$ 接近性。
