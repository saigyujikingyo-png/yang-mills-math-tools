# 一只普通短圆，按三位 Fourier 分解读中性纯度

在 [TRACE](TRACE.md) 的接线上再给一个结果。只取**普通**圆，读普通伴随分箱和每条带的三个号。只须在报告表上取一次正的平方根和，便能恢复真实**中性**纯度。实际三向投影仍计在目标谱内。整个误差只需普通更短时长的迹界和 [SWITCH](SWITCH.md) 的穿带估计。这也给普通各电角色分开的有限格谱误差。

## 1　入口及实际可读的数

沿用 (W4)–(W10)，本页取 \(P=I\)，\(l\) 为短圆格步。另约定在解码失败或箱算法失败时，在初层沿三条给定基本直圈取 \(s_e\) 的三个乘积作为回退报告。它们对顶点中心规不变，**任何场**在整带同时乘平坦截口 \(z\in F=(\mathbb Z/2)^3\) 时都有
\[
                    (a,\sigma)\longmapsto (a,z\sigma)
\]
几乎处处成立。这里 \(a\) 是伴随箱号。回退场仍由 (W3) 坏事件剔除，保测换接及上端不变。

普通短圆 \(la_{\rm lat}=u/32\) 上令两份报告为 \((a,\sigma),(b,\tau)\)，只留
\[
 q_{abz}=\Pr(a,b,\sigma\tau=z),\qquad
 C_{ab}=\frac1{\sqrt8}\sum_{z\in F}\sqrt{q_{abz}},\quad
 R=\operatorname{Tr}C^2,\qquad N_4=\operatorname{Tr} C^4 .
\]
两份报告的相对号保留，公共号可忘。则 \(1/8\le R\le1\)，并有
\[
 \boxed{\quad
   \left|R-\frac{K^0(l)}{K(l)}\right|\le 2E,\qquad
   \left|\frac{N_4}{R^2}-\frac{K^0(2l)}{K^0(l)^2}\right|\le 32E ,
   \quad}                                                        \tag{W18}
\]
其中
\[
 \begin{split}
   \eta &= K(l-2m)/K(l)-1,\qquad \alpha=N(2D\sqrt r)^m ,\\
   E&=\sqrt{2\eta}+2\sqrt{2(\alpha+2B+5\eta)}+4\sqrt\eta .          \tag{W19}
 \end{split}
\]
\(B,N,D,r\) 取 (W3) 的普通版本，使用 [DECODE](DECODE.md) 的固定门槛时以 \(B_{b_0}\) 代 \(B\)。有 \(\eta\le(4m/l)[K(l/2)-1]\)，故每个固定物理盒 \(E\to0\)。由 [R106 (C1+)](../physical-thermalcheck106/README.md)，只要一个固定的 \(u>0\) 满足
\[
        \limsup \left(N_4-\frac{29}{49}R^2\right)\ge0 ,
\]
沿同一相容原提取便有
\(\inf_\xi\Delta_\xi\ge8\sqrt8/(11\cdot 2^{22}u)>2^{-21}/u\)。
这里的下端仍需实际普通圆读数，证明没有把未测的 \(R^2\) 取成 \(1/64\)。

## 2　一次带内换接直接控制整行

用普通首根归零的 \(T\)，记
\[
 D_l(x)=T^l(x,x),\quad
 v_x(y)=\frac{T^{l/2}(x,y)}{\sqrt{D_l(x)}},\quad
 \langle v_x,v_{x'}\rangle=\frac{T^l(x,x')}{\sqrt{D_l(x)D_l(x')}} .
\]
\(v_x\) 是 \(L^2(dy)\) 非负单位向量，顶点规变不改它。定义带上的有限测度
\[
        d\gamma(C)=\frac{w(C)\sqrt{D_l(x_-)D_l(x_+)}}{K(l)}\,dC,
              \qquad M=\gamma(1).
\]
由 \(T^m\) 为收缩及逐点 Gram 不等式，
\[
     1\ge M\ge \int\langle v_{x_-},v_{x_+}\rangle\,d\gamma
            = K(l+m)/K(l)\ge1-\eta .
\]
末步由各根在归零后非增凸。真实短圆的一带边缘
\(d\mu=w(C)T^{l-m}(x_-,x_+)\,dC/K(l)\) 满足
\[
             \int|d\mu-d\gamma|\le 2\eta .
\]
确实两者先各与 \(w(C)T^l(x_-,x_+)\,dC/K(l)\) 比较。后者从 \(\gamma\) 中扣去后非负，余量至多 \(\eta\)。另一个差的核 \(T^{l-m}-T^l\) 正半定，取逐点绝对值后仍由其两端对角的几何平均上控。与 \(T^m\) 积分，按收缩界至多 \([K(l-m)-K(l)]/K(l)\le\eta\)。因此 \(\gamma(\mathcal B)\le B+2\eta\)。

给定一带报告 \(i=(a,\sigma)\)，独立取两份 \(\gamma(\cdot\mid i)\)。由于 \(\gamma\) 在两端的额外因子是相同单片函数的积，[SWITCH](SWITCH.md) 交换右端是这对扩充测度在成功事件上的保测对合。写 \(\bar v_\pm(i)=E_\gamma[v_{x_\pm}\mid i]\)。把同带的内积与跨带的内积比较，成功部分精确相同，失败部分两者都在 \([0,1]\)。按报告质量加权，
\[
 \int\langle\bar v_-,\bar v_+\rangle\,d\gamma
     \ge K(l+m)/K(l)-M\alpha-2\gamma(\mathcal B).
\]
因此
\[
   \int\|v_{x_-}-\bar v_-(i)\|^2\,d\gamma
       \le 2(\alpha+2B+5\eta).                                   \tag{W20}
\]
这里右侧先上控两端条件方差积分之和，用
\(\|\bar v_-\|^2+\|\bar v_+\|^2\ge2\langle\bar v_-,\bar v_+\rangle\)。
此步实际删掉了给定报告以后其它边和中心提升对整条热行向量的影响。

## 3　首根参考律和全部电角色

沿用 (W14) 的普通参考概率 \(\nu\)。置 \(a_0(x)=\sqrt{D_l(x)}/\varphi(x)\)，定义
\[
             d\mu_*(C)=a_0(x_-)^2\,d\nu(C)/K(l).
\]
这是概率，起片边缘为 \(\pi_l(dx)=D_l(x)dx/K(l)\)。\(\gamma\) 相对 \(\nu\) 的密度为 \(a_0(x_-)a_0(x_+)/K(l)\)。故
\[
   \|\sqrt{\mu_*}-\sqrt\gamma\|_2^2
      \le \int (a_0(x_-)-a_0(x_+))^2\,d\nu/K(l)=2(1-M)\le2\eta .
\]
对 (W20) 用同一预测器，逐点误差范数至多 \(\sqrt2\)，因为向量非负且范数至多一。改取 \(\mu_*\) 的最佳预测后得
\[
   \left(E_{\mu_*}\|v_{x_-}-E_{\mu_*}(v_{x_-}\mid i)\|^2\right)^{1/2}
        \le \sqrt{2(\alpha+2B+5\eta)}+2\sqrt\eta=:L .               \tag{W21}
\]

在 \(L^2(\mu_*)\) 上考虑两带核
\[
        h(C,D)=\frac{\sqrt{K(l)}\,T^{l/2}(x_-,y_-)}
                    {\sqrt{D_l(x_-)D_l(y_-)}} .
\]
其非零部分是普通 \(T^{l/2}/\sqrt{K(l)}\) 的等距搬运。具体地，\(f(x)\mapsto \sqrt{K(l)/D_l(x_-)}f(x_-)\) 是从原 Haar 空间到只看起片的子空间的酉映射，其正交补被该核消去。两行距离就是 \(v_{x_-}\) 间的距离。令 \(J\) 是对报告的条件期望正交投影，按 (W21)
\[
 \|h-JhJ\|_{\rm HS}^2
      \le \|(1-J)h\|_{\rm HS}^2+\|h(1-J)\|_{\rm HS}^2\le2L^2 .
\]
\(JhJ\) 的核为各双报告格内的平均。将它改为
\(h_2=(E[h^2\mid i,j])^{1/2}\)，则 \(\|h-h_2\|_{\rm HS}\le2L\)。
在每格若非负量均值为 \(b\)，均方根为 \(c\)，误差二矩为 \(2c(c-b)\le2(c^2-b^2)\)。

按报告指标归一化基，\(h_2\) 恰是参考联合概率 \(h^2d\mu_*d\mu_*\) 分箱后逐点开根所得矩阵。该概率等于 (W14) 中 \(B_0^2\,d\nu\,d\nu/K(l)\)。实际 \(A_{ij}=\sqrt{p_l(i,j)}\) 以相同正交基放回，按 (W14) 及 Hellinger 收缩，两矩阵相差的 Hilbert–Schmidt 范数至多 \(\sqrt{2\eta}\)。合并有
\[
                         \|A-h\|_{\rm HS}\le E .                  \tag{W22}
\]
公式中的矩阵均在报告空间外补零，概率零箱去掉。参考概率与原律在各有限格具有相同零集。

同时在带的每层空间片乘同一平坦截口保持 \(\mu_*\) 及两带普通联合律。等距映射交织原中心作用和报告上的正则平移，(W22) 可按八个角色直和分解。把每个角色内的奇异值降序补零，用奇异值的 Hilbert–Schmidt 扰动界，再对平方差分解用 Cauchy，得到
\[
       \sum_{\chi,j}
       \left|s_j(A_\chi)^2-
              \frac{e^{-(l a_{\rm lat})E_{\chi j}}}{K(l)}\right|
                          \le 2E .                                \tag{W23}
\]
亦可先有限秩截断，用两组奇异向量交叉系数的模积行列和至多一及重排不等式证明平方距离，再去截断。两边所有奇异值平方和分别都是一，故总系数为二。未作角色间序号配对。

由于公共中心号均匀，\(p_l((a,\sigma),(b,\tau))=q_{ab,\sigma\tau}/8\)。平凡电角色块 \(A_1\) 因而恰为 \(C\)，系数 \(1/\sqrt8\) 不可删。逐个 \((a,b)\) 比较和的平方给 \(1/8\le R\le1\)。从 (W23) 取平凡角色两份非负序列 \(x,y\)，其质量分别为 \(R\) 和 \(K^0(l)/K(l)\)，均至少 \(1/8\)。除以各自质量后，\(\ell^1\) 差至多 \(2\|x-y\|_1/\max(\|x\|_1,\|y\|_1)\le32E\)。概率列 \(p,q\) 的平方和之差等于 \(\sum(p_i-q_i)(p_i+q_i-1)\)，故模至多 \(\|p-q\|_1\)。得到 (W18)。

## 4　普通圆上的有界充分试验

两份独立普通短圆各取一对伴随报告和相对中心号，另加两个独立公平 \(F\) 变量。对同一个记录 \((a,b,c,d,z_1,z_2,z_3,z_4)\) 考虑三份概率
\[
 P=\frac{q_{abz_1}q_{cdz_3}}{64},\qquad
 Q=\frac{q_{bcz_2}q_{daz_4}}{64},\qquad
 S=\frac{q_{abz_2}q_{cdz_4}}{64}.
\]
每份都只要两只普通圆和两个均匀三位组，区别仅为排布。求和即得
\[
              N_4=\operatorname{Aff}(P,Q),\qquad
              R^2=\operatorname{Aff}(P,S).
\]
第一项用 [TRACE §4](TRACE.md) 的公平来源标号和任意保持后验核，得 \(E U_q\le N_4\)。第二项方向相反，对任意预定记录函数 \(1/D'\le f\le D'\)，\(D'\ge1\)，由算术几何平均有
\[
       R^2\le \tfrac12(E_P f+E_S f^{-1}).
\]
故一次原普通盒上的充分条件为
\[
       \boxed{\qquad
       \limsup\left[E U_q-
         \frac{29}{98}(E_P f+E_S f^{-1})\right]\ge0 .
       \qquad}                                                    \tag{W24}
\]
各项均可用原概率生成，试函数无需等于后验。对有限格先取条件遍历的试验步数上确界，再取全部有界正 \(f\) 的最优上端，可以复原 (W18) 的精确判据。确实把 \(\sqrt{S/P}\) 截到 \([1/D',D']\)，多付的总量至多 \(1/D'\)。两端截断造成的点态费用分别至多 \(P/(2D')\)、\(S/(2D')\)，包括单侧零格。式 (W24) 只把验收放到无扭曲的普通原场上，未给固定工作量下的后验混合或红外成功下端。
