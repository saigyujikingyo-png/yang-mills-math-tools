# 正动量排序与两种点乘的共同能量

采用 [ANGLE](../physical-affinex103/ANGLE.md) 的有限格输入和全部限序。这里可取任意一组整动量坐标，但一次计算始终使用同一组。单截面的能量 \(w_i\ge0\) 为无量纲真空归一值，\(K(t)\) 为普通热迹，\(M(t)\) 是所选坐标至少一个非零的热迹。定义
\[
 \alpha=\frac{\log K(1)-\log K(32)}{31},\qquad
 J=\tfrac12\log(K(1)K(32))-\log K(33/2),\qquad
 D=2(1-e^{-J}).
\]

## 1　点乘后有一半的质量在窗外

取有限闭能窗 \(I\) 内**全部**字典序正标记编号，含重数，记总数为 \(r\)，总能量为 \(W\)。若 \(r=0\)，下列试向量结论为空。其余情形在原格上按 [ANGLE §1](../physical-affinex103/ANGLE.md) 选取对应的标准正交本征函数 \(f_i\)。以 \(m_i\) 表示其极限整数标记。固定的有限平移群要足够大，使所选整数及其两两和、差在模限制后保留原来的全部相等和不等关系，这只涉及有限集。

令 \(F=(f_i)\)，\(d=|F|^2\)，\(P\) 为这一组函数的正交投影。取两组分量
\[
     G_{ij}=f_i f_j/\sqrt d,\qquad H_{ij}=f_i\bar f_j/\sqrt d .
\]
在 \(d=0\) 时均补零。相应分量外积之和分别记为 \(Q_G,Q_H\)。两者均为正收缩，迹均为 \(r\)。例如固定 \(j\) 对 \(i\) 作 Bessel 估计，再对 \(j\) 求和，得到
\(\sum_{ij}|\langle G_{ij},u\rangle|^2\le \sum_j\|u\bar f_j/\sqrt d\|^2\le\|u\|^2\)。共轭情形同理。

若 \(\langle f_k,G_{ij}\rangle\ne0\)，则 \(m_i+m_j=m_k\)，特别是 \(m_i<m_k\)。先固定 \(i,k\)，对 \(j\) 用 Bessel，得
\[
\begin{aligned}
  \operatorname{Tr}(P Q_G)
   &\le \sum_{i,k:\,m_i<m_k}\int\frac{|f_i|^2|f_k|^2}{d}\\
   &=\tfrac12\left[r-\sum_m\int\frac{d_m^2}{d}\right]
     \le \frac r2\left(1-\frac1b\right),
 \quad d_m=\sum_{m_i=m}|f_i|^2,\quad b=\#\{m_i\}.
\end{aligned}                                                     \tag{A1}
\]
最后用 \(\sum_m d_m^2\ge d^2/b\)。这里同标记但不同重数的项全从严格序中排除。取概率圆的前 \(b\) 个正字符，投影重叠恰为 \((b-1)/2\)。所以即使只取极大的连续正字符窗，统一比例 \(1/2\) 也不能降低。

## 2　共轭点乘一并计价

写 \(\mathcal E(U)=\sum_l\langle U_l,(1-T)U_l\rangle\)，其中 \(T\) 是有限格首值归一的普通转移。若 \(d(x)d(y)>0\)，令
\(z=\langle F(x),F(y)\rangle/\sqrt{d(x)d(y)}\)。两组核的实部和除以 \(\sqrt{d(x)d(y)}\) 等于
\(\Re(z^2)+|z|^2=2(\Re z)^2\)。因此
\[
 4\mathcal E(F)-2\mathcal E(\sqrt d)-\mathcal E(G)-\mathcal E(H)
 =2\iint T(x,y)\sqrt{d(x)d(y)}(1-\Re z)^2\,dx\,dy\ge0.            \tag{A2}
\]
零分母点的被积量补零。此处用非负核及自伴收缩，无需 \(T1=1\)。

由此存在两批极限权 \(q_i^G,q_i^H\in[0,1]\)，分别有总质量 \(r\)，且
\[
 \sum_{w_i\in I}q_i^G\le\frac r2(1-1/b),\qquad
 \sum_i w_i(q_i^G+q_i^H)\le4W.                                    \tag{A3}
\]
第一批只在所选正标记两两和上，第二批只在差上，**允许零标记**。确实在每个有限群下用两算子的对角作权，(A2) 除以无量纲格距 \(\delta\)。截止 \(L\) 以上两批总权合计至多为代价上端除以 \((1-e^{-\delta L})/\delta\)，连零转移根也计入。先对每组固定有限形状和分母取原两层极限，再沿整除链增大分母，任一有限能窗内的真整数标记可完全分离。极限上尾界为 \(4W/L\)，故两批质量保留，能量取下极限。取窗端点时保留整个对应谱簇。(A1) 只投影在正标记部分，因为 \(G\) 在原窗的其余角色上没有分量。

作为直接推论，[ANGLE (3)–(4)](../physical-affinex103/ANGLE.md) 均可取 \(c=1/2\)。若 \(N(a)\) 是非零标记在 \([0,a]\) 内的总数，则
\[
 N(La)\ge(3/2-4/L)N(a),\qquad
 (1/2-4/L)M(t)\le K(t/L)-K(t)\quad(L>1).
\]
对低窗还可用 (A1) 的 \(b\) 修正。特别地 \(L=8\) 时，只要 \(N(a)>0\)，就必有 \(N(8a)>N(a)\)。

## 3　只用原来三个时长

任意 \(v>0\) 都有
\[
 \boxed{\quad
 \frac{M(1)}{K(1)}
 \le \frac{D}{(1-e^{-31v/2})^2}
                \left(1+8e^{4\alpha+12v}\right).
 \quad}                                                           \tag{A4}
\]
证明取 \(I=[\alpha-v,\alpha+v]\cap[0,\infty)\)。由逐项平方恒等式
\[
 \sum_i e^{-w_i}(1-e^{31(\alpha-w_i)/2})^2=K(1)D
\]
得普通窗外热权 \(B\le K(1)D/(1-e^{-31v/2})^2\)。若 \(r=0\) 已足够。否则两批合并后窗外质量记为 \(ar\)，由 (A3) 得 \(a\ge1/2\)。窗内每项费用至少为 \(\alpha-v\)，故窗外平均能量至多
\[
 \frac{4(\alpha+v)-(2-a)(\alpha-v)}a
   =\alpha-v+\frac{2\alpha+6v}a
   \le5\alpha+11v .
\]
每编号两批之和至多为二，故 Jensen 给 \(2B\ge(r/2)e^{-5\alpha-11v}\)。带动量的窗内热权由实共轭至多 \(2r e^{-\alpha+v}\)。相加即得 (A4)。若知窗内正标记只有 \(b\) 种，可把括号内的 \(8e^{4\alpha+12v}\) 改为
\(\frac{8b}{b+1} e^{(4\alpha+12v)b/(b+1)}\)。

取 \(v=2/31\)，结合一份真空给出的 \((e^{31\alpha/2}-1)^2\le K(1)D\)，得
\[
 \frac{M(1)}{K(1)}
 \le  C J e^{4d/31}
 \le  C J(1+\sqrt{2K(1)J})^{8/31},\qquad d=31\alpha .
\]
例如 \(K(1)J^{35/4}\to0\) 且 \(J\to0\) 即足以使全部非零动量的热概率趋零。这里并未得到绝对热权趋零。上述 \(1/2\) 的锐性仅指 (A1)，没有声称 (A4) 的指数最优。

## 4　边界

若只给非负的平移扭迹，缺少原空间上保正转移的点乘，则连有界 \(d\) 的估计也可能失效。例如取一份平凡真空，另取同一能量 \(w=\varepsilon\) 的两份平凡标记及一对 \(\pm1\)。各正时扭迹为
\(1+2e^{-t\varepsilon}(1+\cos 2\pi\theta)>0\)。当 \(\varepsilon\downarrow0\)，\(J\to0,\ d\to0,\ M(1)/K(1)\to2/5\)。它违反 (A1)–(A3) 的增秩推论及 [POWER (1)](../physical-rigid103/POWER.md)。这个反向检验只说明标记表与正扭迹不足，不是原两层表的反例。
