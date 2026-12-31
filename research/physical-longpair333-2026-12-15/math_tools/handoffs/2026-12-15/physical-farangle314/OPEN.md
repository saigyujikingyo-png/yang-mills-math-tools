# 四块切割保留余段指标后的正性估计

2026-12-30。沿 [独立核查](Squares.md) 的 $A_i,B_j,P,Q$ 及 $i^*,j^*$。以下全在原有限矩阵上进行，普通闭合为恒等矩阵。结果对角、单边矩阵、两边带相位的联合插入均适用。

## 一次控制一整组插入

记
\[
 \Lambda(W)=\sum_{i,j,k,l} W_{ij,kl}
   \operatorname{Tr}(B_j A_i B_{l^*} A_{k^*}),\qquad
 W^\Gamma_{il,kj}=W_{ij,kl},\qquad
 R=\sqrt{\operatorname{Tr}P^2\operatorname{Tr}Q^2},\quad Z=\Lambda(I).
\]
这里 $\Gamma$ 仅转置第二组余段指标。对任意有限复矩阵有
\[
 |\Lambda(W)|\le R\sqrt{\|W\|_{\rm op}\|W^\Gamma\|_{\rm op}}.                 \tag{D1}
\]
证明用修订 C3 相同的 $A_i(z),B_j(z)$。左边界在 Hilbert–Schmidt 直和上，将 $M_{ij}=B_j(z)A_i(z)$ 的向量与转置后的 $M_{k^*l^*}$ 的向量按系数 $W$ 配对。取绝对值用算子范数，至多 $\|W\|_{\rm op}\operatorname{Tr}Q^2$。右边界先循环移一位，再用 $N_{il}=A_i(z)B_{l^*}(z)$ 与 $N_{k^*j^*}$，系数恰为 $W^\Gamma$，上端换成 $\|W^\Gamma\|_{\rm op}\operatorname{Tr}P^2$。取中点即证。

例如选对角符号即得
\[
 \sum_{ij}|\operatorname{Tr}(B_jA_iB_{j^*}A_{i^*})|\le R.
\]
故逐接缝指派看见的负贡献总质量至多 $(R-Z)/2$。同样对任何实对称 $0\le W\le I$ 且 $0\le W^\Gamma\le I$，在 D1 使用 $I-2W$ 得
\[
                 -(R-Z)/2\le\Lambda(W)\le (R+Z)/2.                       \tag{D2}
\]
特别地，只开一组余段时，$W=K\otimes I$ 可取任意实正收缩 $K$，包括所有正交投影。若 $C$ 为 $K\mapsto\Lambda(K\otimes I)$ 所对应的实对称矩阵，则 $\operatorname{Tr} C_-=\max_{0\le K\le I}(-\operatorname{Tr}CK)\le(R-Z)/2$。这控制所有负本征值的总和，维数不入常数。

## 任意阶检验

取任意组实矩阵 $U_a,V_a$，$V_a$ 同时正交对角化，写 $L_a=U_a\otimes V_a$。令
\[
 G_{ab}=\tfrac12\Lambda(L_a^tL_b+L_b^tL_a).
\]
对所有实数列 $z_a$，令 $L=\sum z_a L_a$，则 $(L^tL)^\Gamma=L^tL$，因此
\[
            z^tGz\ge-\tfrac12(R-Z)\|L\|_{\rm op}^2 .                    \tag{D3}
\]
可特别取 $V_a=I$，此时第一组矩阵没有共同对角化要求。若 $R=Z$，得到所有阶的半正定性。一般情形也能同时选择一个误差矩阵。对 $W\mapsto\Lambda((W+W^t)/2)$，以 D1 取两范数的较大者，视作子空间 $(W,W^\Gamma)$ 上的线性泛函。有限维 Hahn–Banach 延拓及算子范数与迹范数对偶给实对称矩阵 $X,Y$ 满足
\[
  \Lambda(W)=\operatorname{Tr}(XW)+\operatorname{Tr}(YW^\Gamma)
            \quad(W=W^t),\qquad
  \|X\|_1+\|Y\|_1\le R .
\]
延拓后同时对称化不增迹范数。由 $W=I$ 得 $\operatorname{Tr}X_-+\operatorname{Tr}Y_-\le(R-Z)/2$。删掉这两个负部，在 $W\ge0,W^\Gamma\ge0$ 上同时得到非负泛函。

## 真实形状上的误差尺度

在 C4 的 $w=-\delta$、$0<\delta\le c_*/T$，C1 的普通矩形几何平均 $R$ 满足 $R/Z(S,c)\le e^{CT^2\delta^2}$。由 N8 在零点用一次下支撑、N12 及另一端的 $F_q(+\delta)\le J_q(+\delta)\le e^{C\delta^2/T}$，有 $F_q(-\delta)\ge e^{-C\delta^2/T}$。因此同史归一后的闭合差 $(R-Z)/Z(S,c)$ 至多 $CT^2\delta^2$。有限格上 D1–D3 完全成立。若给出一组在加细时有共同读数的插入，各不等式即可据此传到读数上。对任意变化的余段空间只可沿有界标量读数取子列或上极限，尚未将 $U_a,V_a$ 识别为其他真实斜缝。故此处仍未得到 $E k^2=O(T^3)$。

**复算。** [check.py](squares.py) 还检验 D1 的对角符号上端，以及 D2 在第二组指标对角、每块为零或秩一正交投影时的上端和下端。每块从 $\{-1,0,1\}^4$ 的 40 条非零实直线取投影或取零，以分块各自最大值、最小值相加，精确覆盖每个张量 $41^4$ 组独立选择。此处未穷举任意矩阵插入。
