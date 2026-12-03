# 一份显式的 Wilson 新试词，补上两时距中旧符号漏掉的方向

## 1　读数和门槛

取正有限耦合，时间真空，三条空间周期相等且至少 4，或四维无限格平移不变 Wilson Gibbs 律。无限格用[前轮的反射结论](../mirror-state/DIAGONAL.md)。在时间片 0 取同起点的基本面半迹
\[
 t=P_{xz},\qquad u=P_{yz},\qquad v=\operatorname{sgn}(t-u).
\]
v 均值为零且范数一。P 为一步正转移，\(C(j)=\langle v,P^jv\rangle\)。以下只要 \(C(1)\ge c>0\)，[相邻片双侧积分](../corner-team/seed20-proof.md)式 (11) 给出不依赖空间体积的 c。该步只用两片七边、时间规键反射与有限能，故同样适用于空间周期柱。有限圆上不把热读数认作真空。

固定 \(k\ge1\)，写 \(a=c^k,\ C=C(k)\ge a\)，最后一步由正转移和 Jensen。令
\[
 0<\delta\le\min(1/2,a/(14\beta)),\qquad
 I={\bf1}\{|t+u|\le1/2,\ |t-u|\le\delta\},\quad p=E I .
\]
旧信息取整个 \(\sigma(v)\)，新试词只加一个 \(v I\)。取
\[
 g=v(p-I),\qquad r=P^kv-Cv.
\]
由 x、y 交换对称，\(g\perp1,v\)，\(\|g\|^2=p(1-p)\)。以下是原作用的严格读数
\[
 \boxed{\quad (g,r)\ge p a/2,\qquad
 \frac{|(g,r)|^2}{\|g\|^2}\ge p a^2/4
          \ge e^{-24\beta}\delta a^2/16=:\zeta.\quad}                \tag{1}
\]
特别地 \(C(2k)-C(k)^2\ge\zeta\)。旧符号读数在 r 上完全失明。因 \(\|r\|^2\le1\)，同一 \(\zeta\) 也是这个方向的相对新增下端。更一般地对任意 \(m=A v+B P^kv\)，投到 \(\operatorname{span}\{v,vI\}\) 的平方至少为
\[
 |A+BC|^2+|B|^2\zeta\ \ge\ \zeta\|m\|^2 .
\]
相对原系数平方和还可用 \(\zeta/3\)，因 \(|A|^2+|B|^2\le 2|A+BC|^2+3|B|^2\)。相同试词在所有允许体积生效，无须拟合基态。首个输入是原中央片，第二个已经传播。没有把 \(P^nv,P^{n+1}v\) 在任意 n 的问题算成已解。

## 2　证据来自两个真实原链接

在两面各选一条私有空间边，给定余下所有链接。把这两条边以球面等距变换写成第一坐标分别为 t,u 的两个单位四元数。余下坐标写成 \(\sqrt{1-t^2}\omega,\sqrt{1-u^2}\omega'\)，\(\omega,\omega'\in S^2\)。这些变换的标架只用其余边。乘积 Haar 的 t,u 密度是 \(4\sqrt{1-t^2}\sqrt{1-u^2}/\pi^2\)。I 的域上 \(|t|,|u|\le1/2\)，密度大于 \(1/4\)，平面面积为 \(\delta\)。两边合计至多碰到 12 张面，真条件密度相对 Haar 至少 \(e^{-24\beta}\)。故 \(p\ge e^{-24\beta}\delta/4\)，且 \(p<1\)。

在该域内只交换 t,u 两个实数，保持 \(\omega,\omega'\) 各自在原边上。Haar、I 和所有其余边不变，v 翻号。每边改变的欧氏弦长不超过 \(2\delta/\sqrt3\)，因为球面曲线的速率是 \(1/\sqrt{1-t^2}\)。方环半迹对单边是单位线性泛函。共面时逐条改边望远相加，Wilson 指数的总变化绝对值至多 \(8\sqrt3\,\beta\delta\)。两点配对后的符号偏置至多 \(\tanh(4\sqrt3\,\beta\delta)\le7\beta\delta\)。对任意不读这两边的 \(|Y|\le1\)，都有
\[
                  |E[v I Y]|\le 7\beta\delta\,p .                     \tag{2}
\]
用第 k 片的 v 作 Y，得 \((g,r)=pC-E[v I Y]\ge pa/2\)。这里没有把条件均值 \(P^kv\) 当成不读中央两边的原场函数。

## 3　旧信息还可包含外部预测

令 \(\mathcal A\) 是中央片中不读所选两边的信息，允许无限多变量，令 \(a_0=E[v|\mathcal A]\)。实际旧信息是 \(\mathcal B=\mathcal A\vee\sigma(v)\)。置
\[
 p_v=\Pr(I=1|\mathcal B),\qquad
 g_{\mathcal A}=(v-a_0)(1-I/p_v).
\]
给定其余全部边，I 内的正负两半各有概率至少 \(p_*=e^{-24\beta}\delta/8\)。故 \(p_v\ge p_*\)，\(E[g_{\mathcal A}|\mathcal B]=0\)，且
\(\|g_{\mathcal A}\|^2\le E[(v-a_0)^2]/p_*\le1/p_*\)。

令 \(m_\pm=E[Y|\mathcal A,I=1,v=\pm1]\)。上面的交换把两个未归一条件测度的密度比控制在 \(e^{\pm 8\sqrt3\beta\delta}\)。归一后只共乘一个常数，密度比的上下端之比至多 \(e^{16\sqrt3\beta\delta}\)。若归一后的密度比在 \([l,L]\) 且均值一，以弦上控 \((x-1)_+\) 给总变差至多 \((L-1)(1-l)/(L-l)\le(\sqrt{L/l}-1)/(\sqrt{L/l}+1)\)，末步等价于 \((\sqrt{lL}-1)^2\ge0\)，常数情形直接为零。故总变差至多 \(\tanh(4\sqrt3\beta\delta)\)。因此 \(|m_+-m_-|\le14\beta\delta\)。按 v 的两值展开，有
\[
 (g_{\mathcal A},P^kv)
 = C-E[a_0 Y]-\tfrac12 E[(1-a_0^2)(m_+-m_-)]
 \ge a-\|a_0\|_2-7\beta\delta.
\]
若 \(\|a_0\|_2\le a/4,\ \delta\le a/(28\beta)\)，则真实信息增益
\[
 \|(\Pi_{\mathcal B\vee\sigma(I)}-\Pi_{\mathcal B})P^kv\|^2
             \ge p_* a^2/4 .                                        \tag{3}
\]
这里可把 \(P^kv\) 换成 r。新增原场读数依旧只有 I，校正器使用真实旧预测。对所有在 x,y 交换下逐个不变且不读两边的旧变量，有 \(a_0=0\)。在固定无限格，上一轮[旧半空间估计](../mirror-state/ODD.md)也可按 a 选足够远的旧域。普通有限周期不能照搬无限格的距离界。

## 4　可用范围

两档 \(\beta=2.299188,2.510363\) 可共同用 \(c=4\cdot10^{-9},\, k=1,\ \delta=10^{-11}\)，满足 (3)。因 \(24\beta<61\) 且 \(e^{61}<10^{27}\)，(1) 给 \(\zeta\ge10^{-56}\)，(3) 给 \(5\cdot10^{-57}\)。这是体积一致的非零性证书，实测时该切口极窄。扩大 \(\delta\) 需要实付 (2) 和 \(C(k)\) 的更好比较。没有建议盲目采样此下端。

v 是有界局域剪切符号，尚未匹配连续 Ward 张量。若固定物理时间后 k 随细化增大，\(c^k\) 和所付切口宽度均可消失。这个结果解决两列起始方向的具体新词问题，晚时最弱方向另由[相邻时间判据](RESIDUAL.md)定位。
