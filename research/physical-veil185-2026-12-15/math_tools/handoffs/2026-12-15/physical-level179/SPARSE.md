# 独立误报率很低时，直接保留各项命中率

2026-12-17。沿 [LV1–8](VECTOR.md) 及 [TF24](../physical-transfer178/TEST.md)。固定 \(r\ge2\) 和 \(\tau>0\)，读法可以不随平移相同，只需每一位置移回原点后的读法都在 LV1 的共同报告 \(C\) 内。不同位置有固定正间隔。\(v=C_0v_0\) 为任意固定正倍辅助时长。现在只需 LV1，有
\[
 \boxed{\quad
 \Psi_r(\tau)\le
 \inf_{q\ge1,\ q\in{\mathbb Z}}
 \left\{{\tau\over D_q}+
       \left(q-{q^r\over D_q}\right)(1-p(v))\right\}+o(1),
 \qquad D_q=(q+1)^r-q^r .
 \quad}                                                       \tag{LV9}
\]
这里的极小指标可在紧范围锁定，证明见下。特别，\(\tau=1\) 时 [TF29](../physical-transfer178/TEST.md) 的两份 \(5/6\)、三份 \(11/14\) 均成立，几何中省掉一个 \(\log X\)。没有把当前厚度下的 Hellinger 行律断言为可用有限次数估计。

## 一　把一个 \(r\) 元判据放入一个向量

任取 \(0\le f\le1\) 满足 \(E_{\nu^{\otimes r}}f\le\tau/M^{r-1}\)，\(\nu=\sum_jp_j\mu_j\)。各位置的独立噪声或后处理可先积去。对每个位置 \(i\)、其余位置的号组 \(J=(j_l)_{l\ne i}\) 定义
\[
 F_{i,J}(y)=\int f(y_1,\ldots,y_{i-1},y,y_{i+1},\ldots,y_r)
                            \prod_{l\ne i}\mu_{j_l}(dy_l).
\]
这是事先选定的一列函数。其向量长度随格增长，但由 \(p_j\ge3/(4M)\)
\[
 \int H\,d\nu\le r(4/3)^{r-1}\tau=:C_r,\qquad
       H(y)=\sum_{i,J}F_{i,J}(y).                              \tag{LV10}
\]
取任意大固定 \(B\ge1\)，把每个位置的记录限制在共同集合 \(G=\{H\le B\}\)。对同一行的 \(r\) 份积，以原权平均，至多损失 \(rC_r/B\)。独立律上的代价只减。用 \(f'=f\prod_i{\bf1}_G(y_i)\) 按原始 \(\mu_j\) 重算 \(F'_{i,J}\)，仍有
\[
             \phi=(F'_{i,J})_{i,J}/\sqrt B,\qquad
  \|\phi(y)\|^2\le B^{-1}{\bf1}_G(y)H(y)\le1 .                \tag{LV11}
\]
这里没有按行的稀有保留事件重新归一。必须先截各位置，再生成全部坐标。

若 \(d(j,k)=\|E_j\phi-E_k\phi\|\le2\sigma\)，固定其他号任意时换掉这一坐标，\(f'\) 在相应积律下的均值至多变 \(2\sigma\sqrt B\)。把原号按 LV3 的一组最大分离中心归类，类内直径 \(\le2\sigma\)。每类任意组相对该类任一对角项的均值差至多 \(2r\sigma\sqrt B\)。只在此处用 [TF25](../physical-transfer178/TEST.md) 将同场得分按真正条件积计算，损失 \(o(1)\)。该比较不用于误报率。

## 二　保留原小分母

删去 \(|Mp_j-1|>\epsilon\) 的 \(o(M)\) 行，类大小记 \(n_i\)，空类弃掉。令 \(t_i\) 是该类对角 \(f'\) 行均值的平均减 \(2r\sigma\sqrt B\)，负值取零。于是
\[
 \begin{split}
 E_{\mathcal P_r}f &\le M^{-1}\sum_i n_i t_i+rC_r/B+
                    2r\sigma\sqrt B+o(1),\\
 \tau M/(1-\epsilon)^r &\ge \sum_i n_i^r t_i .
 \end{split}                                                  \tag{LV12}
\]
全程 \(B,\sigma,\epsilon\) 先固定。对每个固定 \(q\) 用 TF27、LV3，送 \(\epsilon,\sigma\downarrow0\) 再送 \(B\uparrow\infty\) 即得 LV9 大括号的单项。对固定 \(C_0\)，EC52 保留至少 \(7/8\) 指示，留下总型能 \(O(1/v_0)\)。取谱 Jensen 得 \(1-p(C_0v_0)\ge c(C_0)>0\) 充分晚成立。具体是先用 EC52 表 \(F\) 替代保留指示，向量范数平方至少 \(3/4\)，由
\[
 \langle F,P_vF\rangle\ge\|F\|^2
            \exp(-v\|{\cal D}F\|^2/\|F\|^2)
\]
取正下端，再按收缩换回，未保留的对角非负。因 \(q-q^r/D_q\ge q(1-1/r)\)，足够大的 \(q\) 自动不改极小值。证明没有把检测阵列限制为低秩，\(f\) 允许每个实际格重选。

## 三　带名单的读回和无号后验平方

若每个 \(C\) 给至多 \(k\) 个候选号，\(k\) 固定，取 \(\phi(C)\) 为名单的指示向量除以 \(\sqrt k\)。以真号在名单内为成功，得
\[
          \Pr\{\text{成功}\}\le k(1-p(v))+o(1).                \tag{LV13}
\]
确实每类选一个代表律，按该律在名单中的本类号数至多 \(k\)，其余逐坐标误差至多 \(2\sigma\sqrt k\)，最后用 LV3 与边缘近均匀。\(k=1\) 给单号准确上限。

更强地，给每个 \(C\) 取任意非负 \(u_i(C)\) 且 \(\sum_i u_i\le1\)，同一证明给
\[
      E u_A(C)\le 1-p(v)+o(1),\qquad
      E\sum_i\Pr(A=i\mid C)^2\le1-p(v)+o(1).
 \tag{LV14}
\]
第二个读数是给 \(C\) 的两真条件副本匹配率。代入 [XT71–74、99–102](../physical-towers178/README.md) 时，要保留该处实际报告的共同几何及两端的条件读取。若使用的是不同时带的联合报告，必须另证多时带版本，不能将每处分别平移后一律当成同一时带。
