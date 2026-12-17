# 只用两张能级编号表作最大权匹配

本页给出一个有限格谱不等式。它允许任意有序跃迁掩码，包含能差窗、动量差窗和指定能级集合。只计电磁或提升标签相同的跃迁，两个指标都在同一张表内。多重根按独立编号计。单位时间带的宽度固定，故在应用中幂损趋于零。

## 1　矩阵引理，常数为一

设 \(B:\mathcal H_2\to\mathcal H_1\) 是紧算子，\(\operatorname{Tr}|B|^p<\infty\)，\(2<p<\infty\)，\(\alpha=1-2/p\)。给两侧选可数正交基，许可边集合 \(\mathcal D\subset I\times J\) 任意，给**第一侧**可和非负权 \(v_i\)。定义
\[
     M_v(\mathcal D)=
        \sup_{\mathcal M}\sum_{(i,j)\in\mathcal M}v_i ,
\]
其中 \(\mathcal M\subset\mathcal D\) 为有限匹配，左、右两侧各自的编号不重复。即使两侧编号本来同名，也作两份来匹配。则
\[
  \boxed{\qquad
      \sum_{(i,j)\in\mathcal D}v_i^\alpha |B_{ij}|^2
        \ \le\ M_v(\mathcal D)^\alpha
                 \big(\operatorname{Tr}|B|^p\big)^{1-\alpha}.
                   \qquad}                                       \tag{T75}
\]
这是仅用掩码、第一侧的权及该 Schatten 范数能给的最佳常数和上端。给任意匹配，在其边上取 \(|B_{ij}|^p=v_i\)，其他为零，再作共同缩放即可逼近等号。不要求掩码后矩阵的 Schatten 范数仍被原矩阵支配。

**证明。** 先在有限矩阵上把行按 \(v_1\ge\cdots\ge v_n\) 排序，令 \(v_{n+1}=0\)。前 \(k\) 行许可图的最大匹配基数记为 \(r_k\)，\(r_0=0\)。有
\[
       \sum_{\substack{i\le k\\ (i,j)\in\mathcal D}}|B_{ij}|^2
                          \le\sum_{\ell=1}^{r_k}s_\ell(B)^2 ,      \tag{T76}
\]
其中 \(s_\ell\) 是递降奇异值。确实，取最大匹配，从未匹配的行出发，按非匹配边走到列、按匹配边走回行，取所有可达点。若到达未匹配的列就得到增广路，矛盾。取不可达行及可达列，每条许可边被其覆盖，且每条匹配边只取一个端点，所以共 \(r_k\) 个点。令 \(P,Q\) 为这些行、列的投影。左侧至多
\[
       \|B\|_{\rm HS}^2-\|(1-P)B(1-Q)\|_{\rm HS}^2 .
\]
因 \(B-(1-P)B(1-Q)=PB+(1-P)BQ\) 秩至多 \(r_k\)，差的第二项至少为 \(\sum_{\ell>r_k}s_\ell^2\)。也可先投到该秩 \(r_k\) 矩阵的像的正交补直接验证。得 (T76)。

记 \(i_\ell=\min\{k:r_k\ge\ell\}\)。所有行 \(i_\ell\) 可被**同一匹配**覆盖。逐行加入，只在基数增加时取增广路。前一步匹配已在旧图最大，新行尚未匹配，故新图的增广路必须从新行出发，增广后全部旧匹配行仍被保留。增广路的存在可用上段的可达点证明，若没有就已有等基数点盖。因每个前缀的可匹配行数至多 \(r_k\)，分部求和给
\[
                       M_v(\mathcal D)=\sum_\ell v_{i_\ell}.
\]
最后用 (T76) 得
\[
 \begin{split}
   \sum_{\mathcal D}v_i^\alpha |B_{ij}|^2
     &\le\sum_{k=1}^n(v_k^\alpha-v_{k+1}^\alpha)
                                  \sum_{\ell\le r_k}s_\ell(B)^2\\
     &=\sum_\ell v_{i_\ell}^\alpha s_\ell(B)^2
       \le\left(\sum_\ell v_{i_\ell}\right)^\alpha
                              \left(\sum_\ell s_\ell(B)^p\right)^{2/p}.
 \end{split}
\]
对可数矩阵，取有限行列子矩阵，最大权与 Schatten 范数均不增。非负项单调收敛即得 (T75)。

## 2　热跃迁的计数上端

沿用 [PRESSURE §1–3](PRESSURE.md) 的 \(T_a,b_a,B^a,\theta_a\)。允许加入 [LIFT §5](LIFT.md) 的核，此时能量用绝对根。令 \(C_*=\max(1,f\sum_a b_a)\)，全是标量核时可取 \(f=1\)。对每个扇区任取边集 \(\mathcal D_a\)。设
\[
       \mathfrak M_{R,N}(\mathcal D)=
          \sum_a \frac{b_a}{Z}
            \sup_{\mathcal M_a\subset\mathcal D_a}
                       \sum_{(i,j)\in\mathcal M_a}e^{-R E_i^a}
                                                                    \tag{T77}
\]
为左端匹配质量。则任意一份宽 \(w\)、幅度至多一的共同带插入，在 \(p=R/w\) 偶整数且 \(p>2\) 时满足
\[
 \boxed{\qquad
       \sum_a\sum_{(i,j)\in\mathcal D_a}
           \frac{b_a}{Z}e^{-(R-2w)E_i^a}|B^a_{ij}|^2
              \le C_*^{\,1-\alpha}\,
                                \mathfrak M_{R,N}(\mathcal D)^\alpha .
                   \qquad}                                       \tag{T78}
\]
逐扇区用 (T75)，\(v_i=e^{-RE_i^a}\)。按 \(b_a/Z\) 再作一次 Hölder，结合 \(\operatorname{Tr}|B^a|^p\le f Z\) 即得。这里 \(E_i^a\) 与分母用同一真空归一。只在挑选可匹配边时各表的共同能量原点可自由平移。

只取能差窗 \(I=(u,v)\) 时，写 \(\mathcal D_a(I)=\{(i,j):u<E_j^a-E_i^a<v\}\)，简记 \(\mathfrak M_{R,N}(I)\)。行按能量升序扫描。每次取**尚未匹配中最小的合格列能量**，找不到就跳过。此法给出 (T77)。证明可对每个有限前缀用交换。当前贪心选择为 \(j\)，一份最优匹配若给当前行更后的列 \(j'\)，且 \(j\) 已给后行，则 \(j'\) 也合于后行，因为其下限不超过 \(E_j\)，上限不小于当前上限。对调即可。若当前行漏配且 \(j\) 给后行，用当前更高的热权替换。若 \(j\) 未配直接补入或更换。对无穷序列，正根每个有界能段有限，有限前缀已见全部候选列，取极限。闭、半开窗用相应端点规则同样可行。

在只有一个能差窗时，只要有指定的**起点集合** \(S_a\) 和**终点集合** \(T'_a\) 覆盖全部边，就有
\[
   \mathfrak M_{R,N}(I)
     \le\sum_a\theta_a\big[\nu_{a,R}(S_a)
                        +e^{Rv}\nu_{a,R}(T'_a)\big].
                                                                    \tag{T79}
\]
因为每个终点至多计一次，且相应起点的热权至多为其 \(e^{Rv}\) 倍。取同一外尾作两集合可恢复 [T60](PRESSURE.md) 的指数，但直接用 (T77) 不需要先预估指数小外尾。

## 3　扣除任意集合上的不可见贡献

若 \(\lim_R\limsup_N\mathfrak M_{R,N}(\mathcal D)=0\)，则对任一固定真点词，上式左侧使用该真词后也趋零。理由是先用 [T57](PRESSURE.md) 前的同一棋盘代理，取任意固定精度和相应有限共同幅度。差的零时距平方控制任一子集合，原代理本身用 (T78) 上控，再令精度趋零。对任意候选子列都可这样做，故不需要先知道 \(\mathcal D\) 的极限形状。特别某种慢跃迁若虽有许多起点但只通向少数终点，(T77) 可直接把它删掉。

若使用一组满足 [T56](PRESSURE.md) 的表，且有某支撑相在 \(I=(u,v)\Subset(0,\infty)\) 有能谱，(T57) 的同一推理给一个固定精度的有界代理，其左端限制在 \(I\) 仍有严格正下端。因此
\[
     \boxed{\quad
         g_{\rm phys}<v
           \quad\Longrightarrow\quad
           \liminf_R\liminf_N\mathfrak M_{R,N}((u,v))>0
                 \qquad(0<u<v).
                    \quad}                                       \tag{T80}
\]
这里用 [T74](SLOW.md)，物理正能沿 Lorentz 轨道没有内部空窗。故即使目的只在证某一个共同正下界，也可以在**离零有正距离**的任一个窗内检验匹配质量是否趋零，若是则所有相的隙至少为该窗右端。无需在趋零区间内逐窗检查。

(T80) 只有一个方向。允许边包含真实矩阵元为零的边，匹配质量很大不证明物理窗非空。全谱稀疏或方差检验仍需在实际裸历史上验收。
