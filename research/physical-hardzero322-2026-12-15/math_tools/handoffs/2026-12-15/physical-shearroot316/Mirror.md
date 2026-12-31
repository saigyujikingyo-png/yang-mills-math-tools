# 竖层沿两条中线再切后，只付余段的普通首指数

2026-12-31。沿用 [Window417 W3–5](Window.md)、[Prism412 §4](Prism.md)、[Mixed405 M1–18](Mixed.md) 的同史前件。以下论证不要求 W1 的 \(\Gamma\) 小。记 \(A=(1,b),\ C=(b,1),\ L=1-b^2,\ Y=sL\)，先取 \(s,b\) 有理，\(0<b<Y\)，置
\[
                  d=(Y-b)/2,\qquad e=d+b .
\]
取 \(a_*\) 为普通单位紧截面的最大指数。所得上端是
\[
 \boxed{\displaystyle
       \sum_i |r_i(b)|^s\ \le\ e^{b a_*}Z(Y-b,1).}                 \tag{1}
\]
在原格上，若 \(\mu_i\) 为 W3 竖层的根，则更具体地有
\[
 \boxed{\displaystyle
       \sum_i|\mu_i|^2\le \|D_b\|_\infty\,\|D_d\|_2^2
                    =\|D_b\|_\infty Z_M(2d,1).}                  \tag{2}
\]
这里 \(D_t\) 正是 W5 的双块矩阵，范数下标为 Schatten 指数。要把余段同相邻的两个四分之一圆作为**一个**空间作相似变换。这个变换允许三组指标混合，因而 [Cylinder415 (12)、(15)](Cylinder.md) 的单腿优化没有覆盖它。

## 1　竖层的另一对半块

空间方向四等分，原格分母及奇偶先取相容，时间边字一律由下往上，空间边字由左往右。记四分之一圆上的实空间为 \(U\)，\(H=U\otimes U\)，长 \(b\) 的竖边字空间为 \(\mathcal J\)，\(G=H\otimes\mathcal J\)。用 \(B^t_{l,r}\) 表宽 \(1/4\) 高 \(t\) 的矩形，从底到顶，上标 \(t\) 在此处是高度。宽 \(1/2\) 的同高矩形记为
\[
 C^t_{l,r}=\sum_u B^t_{l,u}\otimes B^t_{u,r},\qquad
 D_t=\sum_{l,r} C^t_{l,r}\otimes C^t_{l,r}.
\]
矩阵转置均用 \({}^\top\)。共同减法按各块的实际体积先行分摊。只以普通边内积粘合，下面的中线切割没有使用切向反射。

按 W3 原来两块的次序，原竖层是
\[
 M_{YZJ,zyj}=\sum_{l,r}(C^d_{l,r})_{Yy}
                         (C^e_{rJ,jl})_{Zz}.
\]
把 \(Y,Z,y,z\) 各拆成两个等长字，分别标 1、2。在输出、输入上作**相同的坐标置换**
\[
 \begin{array}{lll}
 (Y_1,Y_2,Z_1,Z_2,J)&\mapsto&(Z_2,Y_1\mid Y_2,Z_1,J),\\
 (z_1,z_2,y_1,y_2,j)&\mapsto&(y_2,z_1\mid z_2,y_1,j).
 \end{array}
\]
两行均取位置 \(4,1,2,3,5\)。在 \(H\otimes G\) 上定义
\[
 \begin{split}
 E_v:H\longrightarrow G,\qquad
       (E_v)_{u'w'J,uw}&=\delta_{u'u}(B^b_{J,v})_{w'w},\\
 F_q:G\longrightarrow H,\qquad
       (F_q)_{u'w',uwj}&=(B^b_{q,j})_{u'u}\delta_{w'w}.
 \end{split}                                                       \tag{3}
\]
关键是 \(F_q E_v=C^b_{q,v}\)，因求和的中线正是 \(J=j\)。

令 \(p\) 为第一块中线的长 \(d\) 字，\(\omega\) 为第二块中线的长 \(e\) 字，写成两种分段
\[
                        \omega=r_0 v=q l_0,
 \qquad |r_0|=|l_0|=d,\quad |q|=|v|=b .
\]
对 \(i=(p,\omega)\) 记
\[
 A_i=E_v C^d_{p,r_0}:H\to G,\qquad
 B_i=C^d_{l_0,p} F_q:G\to H .
\]
则置换后的 \(M\) 精确为
\[
                          \sum_i (B_i\otimes A_i)\Sigma ,          \tag{4}
\]
其中 \(\Sigma:H\otimes G\to G\otimes H\) 为交换。确实第一块右半与第二块左半沿 \(r\) 相接，底部对齐，高 \(d\) 的合块为 \(C^d_{p,r_0}\)，仅第二个四分之一圆还需在顶端接 \(B^b_{J,v}\)。第二块右半与第一块左半沿 \(l\) 相接，顶部对齐，先在第一个四分之一圆底端接 \(B^b_{q,j}\)，再过 \(C^d_{l_0,p}\)。这给出 (4) 的两组输入输出。在 (4) 中 \(r_0,v,q,l_0\) 不可独立求和。单独求遍 \(A_i\) 时 \((p,r_0,v)\) 独立，单独求遍 \(B_i\) 时 \((l_0,p,q)\) 独立。这两点对 \(d<b\) 也成立。

把 \(X\mapsto \sum_v E_v X E_v^\top\)、\(X\mapsto\sum_q F_q X F_q^\top\) 分别记为 \(\mathcal E,\mathcal F\)。矩阵均按行向量化，映射与它的矩阵用相同记号。由 (3) 及以上独立性有
\[
 \mathcal F\mathcal E=D_b,\qquad
 \sum_i A_i\otimes A_i=\mathcal E D_d,\qquad
 \sum_i B_i\otimes B_i=D_d\mathcal F.                              \tag{5}
\]
特别是左式先作两个正映射的合成。它没有宣称把 (4) 的同一组 \(i\) 连续使用两次即可删掉错位。

## 2　短块的平衡

设 \(\mathcal E,\mathcal F\) 是 (5) 的实完全正映射，\(D_b=\mathcal F\mathcal E=D_b^*\)，星指 Hilbert–Schmidt 伴随。对任意 \(\lambda>\|D_b\|_\infty\)，存在 \(G\) 上的实正定矩阵 \(R\)，令
\[
 E'_v=R^{1/2} E_v,\qquad F'_q=F_q R^{-1/2},
\]
则相应双块映射满足
\[
               \|\mathcal E'\|_\infty,\ \|\mathcal F'\|_\infty
                              \ \le\ \sqrt\lambda .               \tag{6}
\]
范数是向量化后从 Hilbert–Schmidt 到自身的算子范数。

在 \(H\) 上取
\[
 K=\sum_{k=0}^{\infty}\lambda^{-k-1}D_b^k(I_H)\succ0,
 \qquad D_b K=\lambda K-I_H .
\]
这里 \(D_b^k\) 是映射幂，逐项半正定来自完全正性。取足够小的 \(\epsilon>0\)，使 \(\epsilon\mathcal E^*(I_G)\preceq I_H,\ \epsilon\mathcal F(I_G)\preceq I_H\)。令
\[
 P=\mathcal E(K)+\epsilon I_G,\quad
 Q=\mathcal F^*(K)+\epsilon I_G,\quad
 R=P^{-1/2}(P^{1/2}QP^{1/2})^{1/2}P^{-1/2}.
\]
因 \(R P R=Q\)，有
\[
 \begin{aligned}
  (\mathcal E')^*\mathcal E'(K)
     &=\mathcal E^*(R\mathcal E(K)R)
       \preceq \mathcal E^* Q
       =D_b^* K+\epsilon\mathcal E^*(I_G)\preceq\lambda K,\\
  \mathcal F'(\mathcal F')^*(K)
     &=\mathcal F(R^{-1}\mathcal F^*(K)R^{-1})
       \preceq\mathcal F P
       =D_b K+\epsilon\mathcal F(I_G)\preceq\lambda K .
 \end{aligned}
\]
以上两只合成都是 Hilbert–Schmidt 空间上的自伴半正定算子，并保持 Hermite 正锥。若其中任一记作 \(N\)，在 Hermite 矩阵上由 \(-cK\preceq X\preceq cK\) 推得 \(-c\lambda K\preceq N(X)\preceq c\lambda K\)。每个本征值实，复矩阵本征向量取 Hermite 实部或虚部至少有一只非零，仍为同一值的本征向量。对其取最小的 \(c\)，得全部本征值至多 \(\lambda\)。这同时控制实反对称方向，证 (6)。整个构造无需 \(D_b\) 满秩或首向量严格正。

## 3　共同切缝的两只 Gram 矩阵

在 (4) 以 \(I_H\otimes R^{1/2}\) 作相似，因输入交换，恰将 \(A_i,B_i\) 分别换成
\(A'_i=R^{1/2}A_i,\ B'_i=B_iR^{-1/2}\)。
所得矩阵记为 \(M'\)。令 \(G_A=(\langle A'_i,A'_j\rangle)_{ij}\)，\(G_B\) 同理。按共同切缝作平方和，一直到下一行的 Cauchy 才分开两组
\[
 \begin{aligned}
 \sum_i|\mu_i|^2
 &\le \|M'\|_2^2
   =\langle G_A,G_B\rangle
   \le \|G_A\|_2\|G_B\|_2\\
 &=\left\|\sum_i A'_i\otimes A'_i\right\|_2
   \left\|\sum_i B'_i\otimes B'_i\right\|_2
   =\|\mathcal E'D_d\|_2\|D_d\mathcal F'\|_2
   \le\lambda\,\|D_d\|_2^2 .
 \end{aligned}                                                     \tag{7}
\]
第一步为复 Schur 三角化。中间的等号分别将实矩阵平方范数展开为 \(\sum_{ij}\langle A'_i,A'_j\rangle^2\) 及其 \(B\) 版。这里只对 Gram 作二次幂，未将一次或三次幂迹作重排。用 (5)、(6) 后，在同一有限格使 \(\lambda\downarrow\|D_b\|_\infty\)，无需 \(R\) 收敛。W5 给 \(\|D_d\|_2^2=Z_M(2d,1)\)，即得 (2)。

## 4　同史取限和原峰

四维各向同性基本表示纯 \(SU(2)\) Wilson 历史，正边概率 Haar，反边取逆，正面一次 \(\exp[-\beta_{\rm W}(1-\Re\operatorname{Tr}U_p/2)]\)。保留时间键、完整 Gauss 迹、整数重数、平移、通量、指定支撑相和实际四体积的共同减法。用 #314 Cut §1 的实有限面截断，先在每只相容原格应用 (2)，再取尽面截断，沿原提取加细扩盒。空间四等分以及 \(b,d,e\) 的偶步须在物理层有限有理菜单上先安排。

由 W4 的整周期识别，取正整数 \(q\) 使 \(qs,qsb\) 都为整数。竖层推进 \(E=(1/2,e)\) 有 \(2qE=qs C+(q-qsb)A\)。所有正整数倍的闭合幂迹相同，故在同一有限格上 \(\{\mu_i^{2q}\}=\{r_i^{qs}\}\) 含非零代数重数，特别 \(\sum|\mu_i|^2=\sum|r_i|^s\)。用 W5 的自伴偶步和
\[
                 \|D_b\|_\infty\le Z_M(kb,1)^{1/k}
\]
先固定任一正整数 \(k\)。按 M5–6、W4 过原格并用 Fatou，得到 \(Z(kb,1)^{1/k} Z(2d,1)\) 上端。在固定物理层、固定有理 \(b>0\) 后才令 \(k\to\infty\)，得到 (1)。因此无须在晚峰对趋零的 \(b\) 直接使用短时间热迹的一致估计。负 \(b\) 由反射换为 \(|b|\)。零斜率直接读普通谱。对固定有理 \(b\) 和实 \(s>|b|/L\)，有理 \(s\) 逼近加 Fatou 即可。若需从有理 \(b\) 到实斜率，在使用 [Branches 的联合行列式](Branches.md) 所定义的实参数非零根时，先在远离零的小围道内保留有限根簇，再令有理斜率趋向实点，最后穷尽根簇。重数由辐角原理保留，右端用普通热迹连续性。M1 本身只需要有理斜率。

正紧段内 \(s\) 与 \(Y-|b|\) 有固定正下端时，A277.2 及普通首指数的有界性给出
\[
                 \sum_i|r_i(b)|^s\le h+O(1+|b|h).
\]
取 \(s=1\)，由 W4、W2 的保迹论证或先用 \(s=1/2\) 删尾，\(\sum_i\Re r_i=Z(A,C)=h+O(1)\)。因此
\[
 \sum_i(|r_i|-\Re r_i)\le C(1+|b|h),\qquad
                   I_p(\eta)\le C_p(1+\eta h).
\]
后式用 M7 和 \((\Im r)^2\le2|r|(|r|-\Re r)\)。在原峰先固定足够大的 \(m\)，再取晚层，\(T\sim m\log(2+h)\)。任给 \(\gamma>0\) 先令 \(m>2/\gamma\) 即有 \(e^{-\gamma T}h=o(1)\)。直接取 M1 的常数 \(c>0\)，固定 \(p=2\) 及 \(0<\gamma<c/8\)，再固定足够大的 \(m\)。令 \(H_0=2+h\)，则
\[
 H_0^2 e^{2\gamma T}\exp\{C_2 I_2(e^{-\gamma T})-cT\}
 \le \exp\{(2/m+2\gamma-c+o(1))T\}=o(1).
\]
故只用 Mixed405 第 4 节的原版 M1 已可在同史前件下推出原峰完整 \(E_{p_1(T)}k^2=O(T^3)\)。另在 \(\log(2+h)\le T\) 上，直接取 \(\gamma=1\) 可得 \(I_p(e^{-T})=O_p(1)\)，也可用其第 5 节的加强版。这一步使用该稿的谱极点、导数控制及非整数时间插回。没有据此验证普通 S1、排除 A277.4 或证明指定相质量隙。

## 5　无权式的损失位置和复算

在第 3 节直接取 \(R=I_G\) 时，两个 Gram 平方范数相等，且
\[
 \|G_A\|_2^2=\|G_B\|_2^2
   =\langle K_{2d}^2,D_b(I_H)\rangle,\qquad
 K_{2d}^2=\operatorname{Tr}_2D_{2d}.
\]
可以不借助这个等式证明 (2)。这里用它说明为什么原单位矩阵可能付出额外费用。具体地，\(\mathcal E^*\mathcal E\) 在双块坐标上为 \(I\) 作用于第一个四分之一圆的双份，另一个四分之一圆的双份则作用
\[
       V=\sum_{v,w}\Big(\sum_J (B^b_{J,v})^\top B^b_{J,w}\Big)
                     \otimes\Big(\sum_J (B^b_{J,v})^\top B^b_{J,w}\Big).
\]
故 \(\|G_A\|_2^2=\operatorname{Tr}D_{2d}(\mathcal E^*\mathcal E)\)。将双块的第二份按 W5 左右镜像还原后，\(V\) 作用在中间连续的半圆。其中第二个四分之一圆随之作反序换面 \(R_U\)。把 \(B^b_{J,w}\) 在第二份作左右镜像，即 \(R_U B^b_{J,w}R_U=B^b_{w,J}\)，得
\[
 (I\otimes R_U)V(I\otimes R_U)
    =\sum_{v,w} (C^b_{v,w})^\top C^b_{v,w}=D_b^*(I_H).
\]
此式中重命名哑指标即可，左右镜像只改第二份。在普通圆柱平移四分之一圆，使这个连续半圆成为第一份。\(D_b=D_b^*\)。对 \(\mathcal F\mathcal F^*\) 作相同计算，连续半圆换到另一端，矩阵乘法变为 \(\sum C^b_{v,w}(C^b_{v,w})^\top=D_b(I_H)\)。从而
\[
 \|G_A\|_2^2
  =\langle K_{2d},D_b K_{2d}\rangle+
   \tfrac12\sum_{v,w}\|K_{2d}C^b_{v,w}-C^b_{v,w}K_{2d}\|_2^2.
\]
最后一式由 \(D_b=D_b^*\) 展开平方得到。若 \(D_b(I_H)=\lambda I_H\)，无权式已经给出 \(\lambda Z_M(2d,1)\)，包括 \(\Gamma\) 很大而半圆完全正映射保标量的情形。一般情形的 (6)–(7) 直接绕开这项交换误差。

**独立计算。** 在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -IB mirror.py`。NumPy 的对象整数重建 36 组两值有限格，逐行拼出 W3，并从两条中线重建 (3)–(5)。含退化支撑、非平凡换面、\(d<b\)、\(d=b\)、\(d>b\) 的情形。30 组能检出漏掉输入交换，24 组另从横向普通整行及平移算出相同的两层闭合。任取混合三组指标的整系数可逆相似，核对 (7) 的两只 Gram 平方及共同收缩，再核无权式的普通真空收缩。另以有理数检查 14 组两只中间支撑互相正交的正则化。对同一批 36 组格子的平衡矩阵、正锥不等式和谱和作浮点复核，容差 \(2\cdot10^{-8}\)，谱平方和除以 (2) 右端的比值约在 \(0.0519616\) 至 \(1\) 之间。浮点部分只用于查错。有限计算不验证 Wilson 同史极限或 M1 的分析前件。
