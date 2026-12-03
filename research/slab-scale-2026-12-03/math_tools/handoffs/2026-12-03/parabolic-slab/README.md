# 两位置剪切与空间带预测

[主稿](../../../../scalar/shear_parabolic_slab.md)给径向涂抹的空间旋度恒等式、固定距离和增长距离两种极限，以及原周期绕回的显式代价。仅凭同一格族上的空间反射，可将一条带内的预测份额变为两位置的平移损失下界。[原格记账](WILSON.md)使用四钉勘误后仍有效的通用面估计。裸空间面给随格步指数衰减的下界。物理源需要的下界尚未得到。

## 复算与反例

从解压根或项目根运行。Python 需要 NumPy 与 SciPy，Lean 4.32.0 可选。命令只读。

~~~sh
D=math_tools/handoffs/2026-12-03/parabolic-slab
OPENBLAS_NUM_THREADS=1 python3 -B $D/check.py --lean
python3 -B $D/row.py 4 --eta 1/4 --q 1/2 --periods 6 --boxes '[["1","1"],["4/5","9/10"],["1/5","1/4"]]'
~~~

行程序的第一行作用在 H,C，第二行作用在 H,C,score，第三行作用在 score,H。score 是任意合格试词的 \(2E O_+g-Eg^2\)。第二、三行相加等于第一行乘 \(2q/n\)。检查区间须用同一工作事件，示例是人为输入。检查含 96 组有理行，120 个有限周期等号例，11 条 Lean 标量算术。Lean 未形式化谱论、反射或极限。

* [有理复核](proof.json)包含人工周期锐例和[无质量自由标量应力](../odd-curl/CONTROLS.md)的点源对照，\(H=t^{-10}, C=(t^2-4z^2)/(t^2+z^2)^6\)。后者在 \(z=1,t=n\) 时每阶平移损失严格为正，但乘 n 后至多 \(10/n\)，由 \(1-(1+u)^{-6}\le6u\) 得出。点源对照只用分离点，未当作 Wilson 配对。
* [正质量壳](shell.json)用三种质量、四组分离点比较直接角积分与径向导数。两边均略去同一角常数，数值容差仅作实现检查。令 \(u=p_3/|p|\)，先平均方位角所得因子为 \(p^2(1+u^2)/2+p^4[u^2(1-u^2)/2+(1-u^2)^2/8]/s\)。
* [旧场](fields.json)逐份保留两侧，不以样本上的负 H 做分母。该八链回溯检验没有在独立链上确认。
* 第 265 阶段旧空间亲和度仍为目标约 20.91 倍，见[旧表复核](../odd-curl/audit.json)。新判据没有补上这笔预算。

## 来源对照

2026 年 12 月 3 日沿用 48 小时来源缓存。固定的 [Wilson 应力截面](../odd-curl/WILSON.md)按原版本，未切换构造。[Osterwalder 与 Seiler 的格点正性](https://doi.org/10.1016/0003-4916(78)90039-8)提供反射正性的背景，本文只用站点面的条件独立。空间带 120 个等号例检验有限绕回。连续壳直接用动量积分，径向核亦可对照 [DLMF 10.32](https://dlmf.nist.gov/10.32) 的修正 Bessel 函数表示。两者都不提供实际 Wilson 的晚阶正余量。沿用[公开方法包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/d50f4c80853db0c9fe395ffe9ab0a46eeb4a38ee/research/math_tools/handoffs/2026-12-02/model-methods-round2)的对偶等号例与已知反例分离测试。未把方法来源当作外部动力学输入。
