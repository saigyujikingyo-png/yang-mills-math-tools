# 四带条件熵证书与任意维数的有限检验

本页沿用 [WIDTH](WIDTH.md) 的归一 \(\omega\) 与 \(S=S(\omega)\)。
只取一张空间片，按第一坐标分为连续的四条带 \(A,B,C,D\)。
每根边归到起点所在带，跨带边不能删。算子在整张张量积上按零延拓。
\(S_E\) 为 \(\omega\) 约化到 \(E\) 的熵。以下的 \(\langle\cdot\rangle\)
对原排序和循环移一位的排序取平均。强次可加给
\[
 \begin{split}
 \log K_*\le S
  &=\big\langle(S_{ABC}-S_D)+(S_{CDA}-S_B)+ I(A:C)-I(B:D\mid AC)\big\rangle\\
  &\le\big\langle(S_{ABC}-S_D)+(S_{CDA}-S_B)+I(A:C)\big\rangle.                          \tag{35}
 \end{split}
\]
\(A,C\) 要同时有物理厚度，且隔着有物理厚度的 \(B,D\)。
若四带等宽、原律平移不变，右端为
\(2(S_3-S_1)+I(A:C)\)，下标为连续带数。
这在有限格精确成立，没有对某次外部取样再平均的额外分母。
不等宽时先展开
\(I(B:D|AC)=S_{ABC}+S_{CDA}-S_{AC}-S\)，再平均。
此时 \(S_A+S_C-S_B-S_D\) 只在两种排序合并后才消失。
只用单一不等宽排序须将两处减项改成 \(S_A,S_C\)，无法当场消去边界。
在同一指定提取若右端能给 \(O(\log m)\) 并满足
[所需系数](../physical-spectral92/ROOF.md)，即可接回下游。
没有给出这一热力学假设的证明。

## 1　边界费用和红外量必须分开

用 [CUT (26)](CUT.md) 的同切口分解，
\[
 S_{ABC}-S_D=\sum_\lambda r_\lambda[
 S(\operatorname{Tr}_{N_\lambda}\omega_\lambda)
          -S(\operatorname{Tr}_{M_\lambda}\omega_\lambda)] ,
\]
其中 \(M_\lambda\) 为 \(ABC\) 侧。另一对差分同理。
在 \(A,C\) 无共顶点时，约化密度对两个边界规范群的积不变。
对每个边界表示块，其表示因子都是单位混合态。
分别从 \(AC\) 和 \(A,C\) 的单侧密度中删去这些单位混合态，
保留全部类型标签和重数空间，就得到完全相同的 \(I(A:C)\)。
这从三个熵中 \(\log d_\lambda\) 的边缘平均相消立即得到。
因此 (35) 的三项可以全部在去掉表示矩阵腿的表上计算。
\(\log d_\lambda\) 的消去没有让理论变成阿贝尔理论，
允许的多腿不变张量及其热权留在重数密度中。

对纯真空 \(S=0\)，两个差分都为零，但上端仍包含 \(I(A:C)\)。
例如四位的纯态 \((|0000\rangle+|1111\rangle)/\sqrt2\)
给这项 \(\log 2\)。对其非相干等权混合，右侧各项的数值完全相同，
而 \(S=\log2\)。由此只给所有真子集的密度也不能任意削减该项。
这组张量例没有要求原局部作用。还可在含有不相交内部闭路的
四带各选两份正交规范态，说明 Gauss 投影本身也不够。

若能付两项差分和 \(I(A:C)\)，无需测 \(I(B:D|AC)\)。
对于内外体积次数差，不能擅自用同一处理的两个不同误差相抵。
特别地，在纯积热模型上 (35) 上端恰为全熵，
所以本式不会无条件压低体积幂。

## 2　只有正整数副本时的上下界

对三项右端重新合并，只需两次排序的 \(S_{ABC},S_{CDA},S_{AC}\)，符号依次为正、正、负。
有限维密度 \(R\) 满足
\[
 L_n(R)=\sum_{j=1}^n{\operatorname{tr}R(I-R)^j\over j}
       \le S(R)\le L_n(R)+{\operatorname{rank}R\over n+1}.           \tag{36}
\]
对每个正本征值 \(p\)，余项至多
\(p\sum_{j>n}(1-p)^j/(n+1)\le1/(n+1)\)。
若只有 \(\operatorname{tr}R^\theta\) 的上端，\(0<\theta<1\)，则
\[
       S(R)-L_n(R)
       \le {[(1-\theta)/e]^{1-\theta}\over(1-\theta)n^{1-\theta}}
                                      \operatorname{tr}R^\theta .   \tag{37}
\]
因为 \(p(1-p)^j\le p^\theta[(1-\theta)/(ej)]^{1-\theta}\)。
每个 \(L_n\) 都是整数迹幂的有限和。对区域 \(E\)，用 \(j\) 份
\(\omega\) 作 \(E\) 上的循环置换，其余边不动，给
\(\operatorname{tr}(\omega_E^j)\)，是 \(j\) 个原圆在同一切口的正积分比。
归一须用未换的 \(j\) 次配分。可以先在原空间上做此操作，裁荷后需另控误差。

紧群固定有限格上 (37) 总可有显示上端。以坐标乘积度量的
\(B=1-\Delta_E\) 为例，令 \(m\) 正整数使
\(\operatorname{tr}B^{-m\theta/(1-\theta)}<\infty\)。
在 \(B\) 的本征基上对 \(p^\theta\) 用凹性，再用 Hölder，
\[
 \operatorname{tr}R^\theta
   \le (\operatorname{tr}B^m R)^\theta
                       (\operatorname{tr} B^{-m\theta/(1-\theta)})^{1-\theta}.
\]
对 \(R=\omega_E\)，首个迹为 \(\Psi\) 上的平方导数预算
\(\|B^{m/2}\Psi\|^2\)。取 \(m\) 偶数，直接对有限原面权求导即可。
例如每条空间边 \(e\in E\) 的正交导数在相邻原面上作用，
任意 \(q\) 阶有序导数的作用绝对值至多 \(6\beta C^q\)，
\(C\ge1\) 上控指定表示的基生成元算子范数。
在半磁权情形同一原边相关项的总权至多六。
对指数求导按集合分割求和，逐点正性允许在积分前界住分子，故
\[
    \|B^{m/2}\Psi\|
    \le (1+d|E|)^{m/2} m^m C^m(1+6\beta)^m.
\]
末个负幂迹按每边 Peter–Weyl 重数 \(d_\lambda^2\) 和
\(1+\sum C_\lambda\) 求和，取 \(m\theta/(1-\theta)>d|E|/2\)。
这是固定格可验证性说明。沿细化，截断深度可极大，(36) 和 (37) 本身不解
量子子区熵所需的精度。尤其只给有限阶低精度副本时不能使用未付尾项的形式求和。
