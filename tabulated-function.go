package tabulatedfunction

import (
	"bufio"
	"container/heap"
	"fmt"
	"math"
	"os"
	"slices"
)

type Trapolation int

const (
	TrapolationLinear   Trapolation = 0
	TrapolationShift    Trapolation = 2
	TrapolationMinMax   Trapolation = 3
	TrapolationOpposite Trapolation = 4
	TrapolationNearest  Trapolation = 5
	TrapolationCosine   Trapolation = 6
)

type TabulatedFunction struct {
	ixmin, ixmax, iymin, iymax float64
	istep                      float64
	changed                    bool
	Order                      int
	Trapolation                Trapolation
	Size                       int
	X                          []float64
	Y                          []float64
	epoch                      []uint32
	indices                    []uint32
	nextIndex                  uint32
}

// Create
func New() *TabulatedFunction {
	return &TabulatedFunction{
		Order:       1,
		Trapolation: TrapolationLinear,
		Size:        0,
		changed:     false,
		nextIndex:   1,
	}
}

// splinevalue
func (f *TabulatedFunction) F(xi float64) float64 {
	l := len(f.X)
	if l == 0 || math.IsNaN(xi) {
		return math.NaN()
	}
	k, found := slices.BinarySearch(f.X, xi)
	if found {
		return f.Y[k]
	}

	var left, right int
	if k >= l {
		right = l - 1
	} else {
		right = k
	}
	if k == 0 {
		left = 0
	} else {
		left = k - 1
	}

	return f._interpolate(xi, left, right, f.Trapolation)
}

func (f *TabulatedFunction) Trapolate(xi float64, trapolation Trapolation) float64 {
	l := len(f.X)
	if l == 0 || math.IsNaN(xi) {
		return math.NaN()
	}
	k, found := slices.BinarySearch(f.X, xi)

	var left, right int
	if found {
		if k == l-1 {
			right = k
		} else {
			right = k + 1
		}
		if k == 0 {
			left = k
		} else {
			left = k - 1
		}
	} else {
		if k >= l {
			right = l - 1
		} else {
			right = k
		}
		if k == 0 {
			left = 0
		} else {
			left = k - 1
		}
	}

	return f._interpolate(xi, left, right, trapolation)
}

func midpoint(a, b float64) float64 {
	if (a < 0) != (b < 0) {
		return a*0.5 + b*0.5
	}
	return a + (b-a)*0.5
}

func (f *TabulatedFunction) allocIndex() uint32 {
	if f.nextIndex == 0 {
		f.NormaliseIndices()
		if f.nextIndex == 0 {
			for i := range f.indices {
				f.indices[i] = uint32(i + 1)
			}
			f.nextIndex = uint32(len(f.indices)) + 1
		}
	}
	id := f.nextIndex
	f.nextIndex++
	return id
}

// _interpolate calculates the value at xi based on the surrounding points.
// It assumes left and right indices are correctly set.
func (f *TabulatedFunction) _interpolate(xi float64, left, right int, trapolation Trapolation) float64 {
	n := len(f.X)
	if n == 0 {
		return math.NaN()
	}
	if right < 0 {
		right = 0
	} else if right >= n {
		right = n - 1
	}

	switch trapolation {
	case TrapolationLinear:
		// If left==right or left is out of bounds, return the boundary value.
		if left == right || left < 0 || left >= n {
			return f.Y[right]
		}
		if f.Order == 0 {
			return f.Y[left]
		}
		// Avoid division by zero if points are not distinct on X.
		dx := f.X[right] - f.X[left]
		if dx == 0 {
			return f.Y[left]
		}
		dy := f.Y[right] - f.Y[left]
		return f.Y[left] + dy*(xi-f.X[left])/dx

	// Step function returning the farther endpoint's Y value (and reflecting
	// across [ymin, ymax] when extrapolating).
	case TrapolationOpposite:
		if left == right || left < 0 || left >= n {
			return (f.GetYmin() - f.Y[right]) + f.GetYmax()
		}

		// Determine if xi is closer to the left or right point.
		mid := midpoint(f.X[left], f.X[right])

		if xi <= mid {
			return f.Y[right]
		}
		return f.Y[left]

	case TrapolationShift:
		if left == right || left < 0 || left >= n {
			return f.Y[right]
		}
		return midpoint(f.Y[left], f.Y[right])

	case TrapolationMinMax:
		if left < 0 {
			left = 0
		} else if left >= n {
			left = n - 1
		}

		if f.changed {
			f.update_spline()
		}

		dMin := math.Abs(f.iymin-f.Y[left]) + math.Abs(f.iymin-f.Y[right])
		dMax := math.Abs(f.iymax-f.Y[left]) + math.Abs(f.iymax-f.Y[right])

		avg := midpoint(f.Y[left], f.Y[right])

		if dMin > dMax {
			return midpoint(f.iymin, avg)
		}
		return midpoint(f.iymax, avg)

	case TrapolationNearest:
		if left == right || left < 0 || left >= n {
			return f.Y[right]
		}
		if math.Abs(xi-f.X[left]) < math.Abs(xi-f.X[right]) {
			return f.Y[left]
		}
		return f.Y[right]

	case TrapolationCosine:
		if left == right || left < 0 || left >= n {
			return f.Y[right]
		}
		dx := f.X[right] - f.X[left]
		if dx == 0 {
			return f.Y[left]
		}
		mu := (xi - f.X[left]) / dx
		mu2 := (1 - math.Cos(mu*math.Pi)) / 2.0
		return f.Y[left]*(1.0-mu2) + f.Y[right]*mu2
	}
	// This is unreachable if all Trapolation values are handled.
	// A panic is better than returning a magic number.
	panic("unhandled trapolation type")
}

func (f *TabulatedFunction) update_spline() {
	var i, j int

	f.changed = false
	i = len(f.X)
	if i == 0 {
		f.ixmin = 0
		f.ixmax = 0
		f.iymin = 0
		f.iymax = 0
		f.istep = 0
		return
	}
	j = i - 1
	f.ixmin = f.X[0]
	f.ixmax = f.X[j]
	f.iymin = f.Y[0]
	f.iymax = f.iymin
	for i = 1; i <= j; i++ {
		if f.Y[i] < f.iymin {
			f.iymin = f.Y[i]
		}
		if f.Y[i] > f.iymax {
			f.iymax = f.Y[i]
		}
	}
	if j > 0 {
		f.istep = f.X[1] - f.X[0]
		for i = 2; i <= j; i++ {
			diff := f.X[i] - f.X[i-1]
			if diff < f.istep {
				f.istep = diff
			}
		}
	} else {
		f.istep = 0
	}
}

func (f *TabulatedFunction) SetOrder(new_value int) {
	// With splines removed, Order > 1 has no effect.
	// 0 = step, 1 = linear.
	f.Order = new_value
}

func (f *TabulatedFunction) SetTrapolation(new_value Trapolation) {
	f.Trapolation = new_value
}

func (f *TabulatedFunction) SetSize(size int) {
	f.Size = size
	if f.Size > 0 && len(f.X) > f.Size {
		f.enforceSizeLimit()
	}
}

func (f *TabulatedFunction) AddPoint(Xn, Yn float64, epoch uint32) float64 {
	if math.IsNaN(Xn) {
		return math.NaN()
	}
	f.changed = true

	n := len(f.X)
	// Fast-path: strictly increasing insertions
	if n == 0 || Xn > f.X[n-1] {
		f.X = append(f.X, Xn)
		f.Y = append(f.Y, Yn)
		f.epoch = append(f.epoch, epoch)
		f.indices = append(f.indices, f.allocIndex())
		f.enforceSizeLimit()
		return Yn
	}

	// Fast-path: updating the latest point
	if Xn == f.X[n-1] {
		f.epoch[n-1] = epoch
		old := f.Y[n-1]
		f.Y[n-1] = Yn
		f.indices[n-1] = f.allocIndex()
		return old
	}

	// Fast-path: strictly decreasing insertions (prepend)
	if Xn < f.X[0] {
		f.X = slices.Insert(f.X, 0, Xn)
		f.Y = slices.Insert(f.Y, 0, Yn)
		f.epoch = slices.Insert(f.epoch, 0, epoch)
		f.indices = slices.Insert(f.indices, 0, f.allocIndex())
		f.enforceSizeLimit()
		return Yn
	}

	i, found := slices.BinarySearch(f.X, Xn)
	if found {
		f.epoch[i] = epoch
		old := f.Y[i]
		f.Y[i] = Yn
		f.indices[i] = f.allocIndex()
		return old
	}

	f.X = slices.Insert(f.X, i, Xn)
	f.Y = slices.Insert(f.Y, i, Yn)
	f.epoch = slices.Insert(f.epoch, i, epoch)
	f.indices = slices.Insert(f.indices, i, f.allocIndex())

	f.enforceSizeLimit()
	return Yn
}

type gapItem struct {
	dist  float64
	left  int
	right int
	verL  uint32
	verR  uint32
}

type gapHeap []gapItem

func (h gapHeap) Len() int { return len(h) }
func (h gapHeap) Less(i, j int) bool {
	if h[i].dist != h[j].dist {
		return h[i].dist < h[j].dist
	}
	return h[i].left < h[j].left
}
func (h gapHeap) Swap(i, j int) { h[i], h[j] = h[j], h[i] }
func (h *gapHeap) Push(x any)   { *h = append(*h, x.(gapItem)) }
func (h *gapHeap) Pop() any {
	old := *h
	n := len(old)
	item := old[n-1]
	*h = old[:n-1]
	return item
}

func (f *TabulatedFunction) enforceSizeLimit() {
	n := len(f.X)
	if f.Size <= 0 || n <= f.Size || n < 2 {
		return
	}

	// Fast-path: single merge (common during streaming AddPoint)
	if n-f.Size == 1 {
		minIdx := 0
		minDist := f.X[1] - f.X[0]
		for i := 1; i < n-1; i++ {
			dist := f.X[i+1] - f.X[i]
			if dist < minDist {
				minDist = dist
				minIdx = i
			}
		}

		f.X[minIdx] = midpoint(f.X[minIdx], f.X[minIdx+1])
		f.Y[minIdx] = midpoint(f.Y[minIdx], f.Y[minIdx+1])
		f.epoch[minIdx] = max(f.epoch[minIdx], f.epoch[minIdx+1])
		f.indices[minIdx] = f.allocIndex()

		f.X = slices.Delete(f.X, minIdx+1, minIdx+2)
		f.Y = slices.Delete(f.Y, minIdx+1, minIdx+2)
		f.epoch = slices.Delete(f.epoch, minIdx+1, minIdx+2)
		f.indices = slices.Delete(f.indices, minIdx+1, minIdx+2)

		f.changed = true
		return
	}

	// Bulk reduction: O(N + k log N) using min-heap + doubly-linked indices
	prev := make([]int, n)
	next := make([]int, n)
	alive := make([]bool, n)
	ver := make([]uint32, n)
	h := make(gapHeap, 0, n-1)

	for i := 0; i < n; i++ {
		prev[i] = i - 1
		if i+1 < n {
			next[i] = i + 1
			h = append(h, gapItem{
				dist:  f.X[i+1] - f.X[i],
				left:  i,
				right: i + 1,
			})
		} else {
			next[i] = -1
		}
		alive[i] = true
	}
	heap.Init(&h)

	remaining := n
	for remaining > f.Size && remaining >= 2 && h.Len() > 0 {
		item := heap.Pop(&h).(gapItem)
		l, r := item.left, item.right
		if !alive[l] || !alive[r] || next[l] != r || prev[r] != l || ver[l] != item.verL || ver[r] != item.verR {
			continue
		}

		f.X[l] = midpoint(f.X[l], f.X[r])
		f.Y[l] = midpoint(f.Y[l], f.Y[r])
		f.epoch[l] = max(f.epoch[l], f.epoch[r])
		f.indices[l] = f.allocIndex()
		alive[r] = false
		ver[l]++
		ver[r]++

		nr := next[r]
		next[l] = nr
		if nr != -1 {
			prev[nr] = l
			heap.Push(&h, gapItem{
				dist:  f.X[nr] - f.X[l],
				left:  l,
				right: nr,
				verL:  ver[l],
				verR:  ver[nr],
			})
		}
		if pl := prev[l]; pl != -1 {
			heap.Push(&h, gapItem{
				dist:  f.X[l] - f.X[pl],
				left:  pl,
				right: l,
				verL:  ver[pl],
				verR:  ver[l],
			})
		}
		remaining--
	}

	w := 0
	for i := 0; i < n; i++ {
		if alive[i] {
			if w != i {
				f.X[w] = f.X[i]
				f.Y[w] = f.Y[i]
				f.epoch[w] = f.epoch[i]
				f.indices[w] = f.indices[i]
			}
			w++
		}
	}
	f.X = f.X[:w]
	f.Y = f.Y[:w]
	f.epoch = f.epoch[:w]
	f.indices = f.indices[:w]
	f.changed = true
}

func (f *TabulatedFunction) LoadConstant(new_Y, new_xmin, new_xmax float64) {
	f.ixmin = new_xmin
	f.ixmax = new_xmax
	f.iymin = new_Y
	f.iymax = f.iymin
	f.X = []float64{f.ixmin}
	f.Y = []float64{f.iymin}
	f.epoch = []uint32{0}
	f.indices = []uint32{f.allocIndex()}
	f.istep = max(0.0, f.ixmax-f.ixmin)
	f.changed = false
}

func (f *TabulatedFunction) Normalise() {
	if f.changed {
		f.update_spline()
	}

	var i int
	ym := math.Max(math.Abs(f.iymin), math.Abs(f.iymax))

	if ym > 0 {
		for i = range f.Y {
			f.Y[i] /= ym
		}
		f.changed = true
	}
}

func (f *TabulatedFunction) NormaliseIndices() (uint32, uint32) {
	if len(f.indices) == 0 {
		f.nextIndex = 1
		return 0, 0
	}

	minIndex := f.indices[0]
	maxIndex := f.indices[0]
	for _, idx := range f.indices {
		if idx < minIndex {
			minIndex = idx
		}
		if idx > maxIndex {
			maxIndex = idx
		}
	}

	// Guard against uint32 overflow in maxIndex - minIndex + 2.
	if maxIndex-minIndex >= math.MaxUint32-1 {
		for i := range f.indices {
			f.indices[i] = uint32(i + 1)
		}
		f.nextIndex = uint32(len(f.indices)) + 1
		return 1, uint32(len(f.indices))
	}

	for i := range f.indices {
		f.indices[i] = f.indices[i] - minIndex + 1
	}
	f.nextIndex = maxIndex - minIndex + 2
	return 1, maxIndex - minIndex + 1
}

func (f *TabulatedFunction) Smooth() {
	n := len(f.Y)
	if n < 3 {
		return
	}

	prev := f.Y[0]
	curr := f.Y[1]
	for i := 1; i < n-1; i++ {
		next := f.Y[i+1]
		f.Y[i] = (prev + curr + next) / 3.0
		prev = curr
		curr = next
	}
	f.changed = true
}

func (f *TabulatedFunction) Multiply(by *TabulatedFunction) {
	if f.changed {
		f.update_spline()
	}
	if by.changed {
		by.update_spline()
	}
	nf := len(f.X)
	nb := len(by.X)
	if nf == 0 {
		return
	}
	if nb == 0 {
		f.Clear()
		return
	}

	// Single-pass O(N + M) two-pointer merge with inline O(1) evaluation.
	capGuess := nf + nb
	newX := make([]float64, 0, capGuess)
	newY := make([]float64, 0, capGuess)
	newEpoch := make([]uint32, 0, capGuess)
	newIndices := make([]uint32, 0, capGuess)

	i, j := 0, 0
	for i < nf || j < nb {
		var x, yf, yb float64
		if i < nf && (j >= nb || f.X[i] < by.X[j]) {
			x = f.X[i]
			yf = f.Y[i]
			bLeft := j - 1
			if bLeft < 0 {
				bLeft = 0
			}
			bRight := j
			if bRight >= nb {
				bRight = nb - 1
			}
			yb = by._interpolate(x, bLeft, bRight, by.Trapolation)
			i++
		} else if j < nb && (i >= nf || by.X[j] < f.X[i]) {
			x = by.X[j]
			yb = by.Y[j]
			fLeft := i - 1
			if fLeft < 0 {
				fLeft = 0
			}
			fRight := i
			if fRight >= nf {
				fRight = nf - 1
			}
			yf = f._interpolate(x, fLeft, fRight, f.Trapolation)
			j++
		} else {
			x = f.X[i]
			yf = f.Y[i]
			yb = by.Y[j]
			i++
			j++
		}

		newX = append(newX, x)
		newY = append(newY, yf*yb)
		newEpoch = append(newEpoch, 0)
		newIndices = append(newIndices, f.allocIndex())
	}

	f.X = newX
	f.Y = newY
	f.epoch = newEpoch
	f.indices = newIndices
	f.changed = true
	f.enforceSizeLimit()
}

func (f *TabulatedFunction) MultiplyByScalar(by float64) {
	for i := range f.Y {
		f.Y[i] *= by
	}
	f.changed = true
}

func (f *TabulatedFunction) Assign(s *TabulatedFunction) {
	if f == s {
		return
	}
	f.ixmin = s.ixmin
	f.ixmax = s.ixmax
	f.iymin = s.iymin
	f.iymax = s.iymax
	f.istep = s.istep
	f.Order = s.Order
	f.Trapolation = s.Trapolation
	f.Size = s.Size
	f.nextIndex = s.nextIndex
	f.changed = s.changed

	f.X = slices.Clone(s.X)
	f.Y = slices.Clone(s.Y)
	f.epoch = slices.Clone(s.epoch)
	f.indices = slices.Clone(s.indices)
}

func (f *TabulatedFunction) Merge(m *TabulatedFunction) {
	if len(m.X) == 0 {
		return
	}
	if len(f.X) == 0 {
		f.X = slices.Clone(m.X)
		f.Y = slices.Clone(m.Y)
		f.epoch = slices.Clone(m.epoch)
		f.indices = make([]uint32, len(m.X))
		for i := range f.indices {
			f.indices[i] = f.allocIndex()
		}
		f.changed = true
		f.enforceSizeLimit()
		return
	}

	capGuess := len(f.X) + len(m.X)
	newX := make([]float64, 0, capGuess)
	newY := make([]float64, 0, capGuess)
	newEpoch := make([]uint32, 0, capGuess)
	newIndices := make([]uint32, 0, capGuess)

	i, j := 0, 0
	for i < len(f.X) && j < len(m.X) {
		if f.X[i] < m.X[j] {
			newX = append(newX, f.X[i])
			newY = append(newY, f.Y[i])
			newEpoch = append(newEpoch, f.epoch[i])
			newIndices = append(newIndices, f.indices[i])
			i++
		} else {
			newX = append(newX, m.X[j])
			newY = append(newY, m.Y[j])
			newEpoch = append(newEpoch, m.epoch[j])
			newIndices = append(newIndices, f.allocIndex())
			if f.X[i] == m.X[j] {
				i++
			}
			j++
		}
	}
	if i < len(f.X) {
		newX = append(newX, f.X[i:]...)
		newY = append(newY, f.Y[i:]...)
		newEpoch = append(newEpoch, f.epoch[i:]...)
		newIndices = append(newIndices, f.indices[i:]...)
	}
	if j < len(m.X) {
		newX = append(newX, m.X[j:]...)
		newY = append(newY, m.Y[j:]...)
		newEpoch = append(newEpoch, m.epoch[j:]...)
		for ; j < len(m.X); j++ {
			newIndices = append(newIndices, f.allocIndex())
		}
	}

	f.X = newX
	f.Y = newY
	f.epoch = newEpoch
	f.indices = newIndices
	f.changed = true
	f.enforceSizeLimit()
}

func (f *TabulatedFunction) Integrate() float64 {
	n := len(f.X)
	if n < 2 {
		return 0
	}
	var sum float64
	i := 0
	for ; i+2 < n; i += 2 {
		h1 := f.X[i+1] - f.X[i]
		h2 := f.X[i+2] - f.X[i+1]
		if h1 <= 0 || h2 <= 0 {
			sum += h1*(f.Y[i]+f.Y[i+1])/2.0 + h2*(f.Y[i+1]+f.Y[i+2])/2.0
			continue
		}
		term1 := (2.0 - h2/h1) * f.Y[i]
		term2 := ((h1 + h2) / h1) * ((h1 + h2) / h2) * f.Y[i+1]
		term3 := (2.0 - h1/h2) * f.Y[i+2]
		sum += (h1 + h2) / 6.0 * (term1 + term2 + term3)
	}
	if i+1 < n {
		h := f.X[i+1] - f.X[i]
		sum += h * (f.Y[i] + f.Y[i+1]) / 2.0
	}
	return sum
}

func (f *TabulatedFunction) Clear() {
	f.X = f.X[:0]
	f.Y = f.Y[:0]
	f.epoch = f.epoch[:0]
	f.indices = f.indices[:0]
	f.ixmin = 0
	f.ixmax = 0
	f.iymin = 0
	f.iymax = 0
	f.istep = 0
	f.changed = false
	f.nextIndex = 1
}

func (f *TabulatedFunction) MorePoints() {
	if f.changed {
		f.update_spline()
	}

	numPoints := len(f.X)
	if numPoints <= 1 {
		return
	}

	newSize := numPoints + (numPoints - 1)
	newX := make([]float64, 0, newSize)
	newY := make([]float64, 0, newSize)
	newEpoch := make([]uint32, 0, newSize)
	newIndices := make([]uint32, 0, newSize)

	newX = append(newX, f.X[0])
	newY = append(newY, f.Y[0])
	newEpoch = append(newEpoch, f.epoch[0])
	newIndices = append(newIndices, f.indices[0])

	for i := 0; i < numPoints-1; i++ {
		x1, x2 := f.X[i], f.X[i+1]
		midX := midpoint(x1, x2)

		newX = append(newX, midX)
		newY = append(newY, f._interpolate(midX, i, i+1, f.Trapolation))
		newEpoch = append(newEpoch, max(f.epoch[i], f.epoch[i+1]))
		newIndices = append(newIndices, f.allocIndex())

		newX = append(newX, x2)
		newY = append(newY, f.Y[i+1])
		newEpoch = append(newEpoch, f.epoch[i+1])
		newIndices = append(newIndices, f.indices[i+1])
	}

	f.X = newX
	f.Y = newY
	f.epoch = newEpoch
	f.indices = newIndices
	f.changed = true
	f.enforceSizeLimit()
}

func (f *TabulatedFunction) Derivative() {
	n := len(f.X)
	if n == 0 {
		return
	}
	if n == 1 {
		f.Y[0] = 0
		f.changed = true
		return
	}
	if n == 2 {
		dx := f.X[1] - f.X[0]
		slope := 0.0
		if dx != 0 {
			slope = (f.Y[1] - f.Y[0]) / dx
		}
		f.Y[0] = slope
		f.Y[1] = slope
	} else {
		// In-place 3-point finite difference matching C++ implementation.
		h0 := f.X[1] - f.X[0]
		h1 := f.X[2] - f.X[1]
		var d0 float64
		if h0 != 0 && h1 != 0 && h0+h1 != 0 {
			d0 = -f.Y[0]*(2*h0+h1)/(h0*(h0+h1)) + f.Y[1]*(h0+h1)/(h0*h1) - f.Y[2]*h0/(h1*(h0+h1))
		} else if h0 != 0 {
			d0 = (f.Y[1] - f.Y[0]) / h0
		}

		yLast3 := f.Y[n-3]
		yLast2 := f.Y[n-2]
		yLast1 := f.Y[n-1]

		hPrev := h0
		yPrev := f.Y[0]
		yCurr := f.Y[1]
		prevD := d0

		for i := 1; i < n-1; i++ {
			hNext := f.X[i+1] - f.X[i]
			yNext := f.Y[i+1]
			var di float64
			if hPrev != 0 && hNext != 0 && hPrev+hNext != 0 {
				di = -yPrev*hNext/(hPrev*(hPrev+hNext)) + yCurr*(hNext-hPrev)/(hPrev*hNext) + yNext*hPrev/(hNext*(hPrev+hNext))
			} else if hNext != 0 {
				di = (yNext - yCurr) / hNext
			} else if hPrev != 0 {
				di = (yCurr - yPrev) / hPrev
			}
			f.Y[i-1] = prevD
			prevD = di
			yPrev = yCurr
			yCurr = yNext
			hPrev = hNext
		}

		hPenult := f.X[n-2] - f.X[n-3]
		hLast := f.X[n-1] - f.X[n-2]
		var dLast float64
		if hPenult != 0 && hLast != 0 && hPenult+hLast != 0 {
			dLast = yLast3*hLast/(hPenult*(hPenult+hLast)) - yLast2*(hPenult+hLast)/(hPenult*hLast) + yLast1*(hPenult+2*hLast)/(hLast*(hPenult+hLast))
		} else if hLast != 0 {
			dLast = (yLast1 - yLast2) / hLast
		}
		f.Y[n-2] = prevD
		f.Y[n-1] = dLast
	}
	f.changed = true
}

func (f *TabulatedFunction) Integral() {
	n := len(f.X)
	if n == 0 {
		return
	}
	if n == 1 {
		f.Y[0] = 0
		f.changed = true
		return
	}
	prevY := f.Y[0]
	f.Y[0] = 0
	for i := 1; i < n; i++ {
		dx := f.X[i] - f.X[i-1]
		currY := f.Y[i]
		f.Y[i] = f.Y[i-1] + (prevY+currY)/2.0*dx
		prevY = currY
	}
	f.changed = true
}

func (f *TabulatedFunction) Expand(n int) {
	if f.changed {
		f.update_spline()
	}
	if len(f.X) < 2 {
		return
	}

	v1X, v1Y, v1Epoch := f.ixmin-f.istep, f.iymax, f.epoch[0]
	v2X, v2Y, v2Epoch := f.ixmax+f.istep, f.iymax, f.epoch[len(f.X)-1]

	midY := midpoint(f.iymin, f.iymax)
	var group []int

	getX := func(i int) float64 {
		if i == 0 {
			return v1X
		} else if i <= len(f.X) {
			return f.X[i-1]
		}
		return v2X
	}
	getY := func(i int) float64 {
		if i == 0 {
			return v1Y
		} else if i <= len(f.Y) {
			return f.Y[i-1]
		}
		return v2Y
	}
	getEpoch := func(i int) uint32 {
		if i == 0 {
			return v1Epoch
		} else if i <= len(f.epoch) {
			return f.epoch[i-1]
		}
		return v2Epoch
	}

	tryInsertFromGroup := func(above bool) bool {
		if f.changed {
			f.update_spline()
			midY = midpoint(f.iymin, f.iymax)
		}
		group = group[:0]
		total := len(f.X) + 2
		for i := 0; i < total; i++ {
			if (getY(i) > midY) == above {
				group = append(group, i)
			}
		}
		if len(group) <= 1 {
			return false
		}
		maxDist := -1.0
		bestIdx := -1
		for j := 0; j < len(group)-1; j++ {
			dist := getX(group[j+1]) - getX(group[j])
			if dist > maxDist {
				maxDist = dist
				bestIdx = j
			}
		}
		if bestIdx == -1 || maxDist <= 0 {
			return false
		}
		idx1, idx2 := group[bestIdx], group[bestIdx+1]
		midX := midpoint(getX(idx1), getX(idx2))
		if f.canInsertPoint(midX) {
			f.AddPoint(midX, midpoint(getY(idx1), getY(idx2)), getEpoch(idx1))
			return true
		}
		return false
	}

	for step := 0; step < n; step++ {
		if len(f.X) < 2 {
			break
		}
		insertedHigh := tryInsertFromGroup(true)
		insertedLow := tryInsertFromGroup(false)
		if !insertedHigh && !insertedLow {
			break
		}
	}
}

func (f *TabulatedFunction) GetStep() float64 {
	if f.changed {
		f.update_spline()
	}
	return f.istep
}

func (f *TabulatedFunction) GetXmin() float64 {
	if f.changed {
		f.update_spline()
	}
	return f.ixmin
}

func (f *TabulatedFunction) GetXmax() float64 {
	if f.changed {
		f.update_spline()
	}
	return f.ixmax
}

func (f *TabulatedFunction) GetYmin() float64 {
	if f.changed {
		f.update_spline()
	}
	return f.iymin
}

func (f *TabulatedFunction) GetYmax() float64 {
	if f.changed {
		f.update_spline()
	}
	return f.iymax
}

func (f *TabulatedFunction) GetNdots() int {
	return len(f.X)
}

func (f *TabulatedFunction) String() string {
	if f.changed {
		f.update_spline()
	}
	return fmt.Sprintf("\nTabulated function:\n"+
		"\tiOrder: %v; changed: %v\n"+
		"\tixmin: %v; ixmax: %v\n"+
		"\tiymin: %v; iymax: %v\n"+
		"\tistep: %v\n"+
		"\tPoints count: %v\n",
		f.Order, f.changed,
		f.ixmin, f.ixmax,
		f.iymin, f.iymax,
		f.istep, len(f.X))
}

func (f *TabulatedFunction) Epoch(epoch uint32) {
	w := 0
	for r := 0; r < len(f.X); r++ {
		if f.epoch[r] >= epoch {
			if w != r {
				f.X[w] = f.X[r]
				f.Y[w] = f.Y[r]
				f.epoch[w] = f.epoch[r]
				f.indices[w] = f.indices[r]
			}
			w++
		}
	}
	if w != len(f.X) {
		f.X = f.X[:w]
		f.Y = f.Y[:w]
		f.epoch = f.epoch[:w]
		f.indices = f.indices[:w]
		f.changed = true
	}
}

// https://github.com/rsmith-nl/ps-lib/blob/main/grid.inc
// https://stackoverflow.com/a/20866012

func (f *TabulatedFunction) DrawPS(path string) (retErr error) {
	file, err := os.Create(path)
	if err != nil {
		return err
	}
	ps := bufio.NewWriter(file)
	defer func() {
		if ferr := ps.Flush(); ferr != nil && retErr == nil {
			retErr = ferr
		}
		if cerr := file.Close(); cerr != nil && retErr == nil {
			retErr = cerr
		}
	}()

	if f.changed {
		f.update_spline()
	}

	// If there are no points, draw a blank page and exit to avoid errors.
	if len(f.X) == 0 {
		_, err = fmt.Fprintf(ps, `%%!PS
showpage
quit
`)
		return err
	}

	hasValidIndices := len(f.indices) == len(f.X)
	var minIndex, maxIndex, rawMin uint32
	sequentialFallback := false
	if hasValidIndices {
		rawMin = f.indices[0]
		rawMax := f.indices[0]
		for _, idx := range f.indices {
			if idx < rawMin {
				rawMin = idx
			}
			if idx > rawMax {
				rawMax = idx
			}
		}
		if rawMax-rawMin >= math.MaxUint32-1 {
			sequentialFallback = true
			minIndex = 1
			maxIndex = uint32(len(f.X))
		} else {
			minIndex = 1
			maxIndex = rawMax - rawMin + 1
		}
	} else {
		sequentialFallback = true
		minIndex = 1
		maxIndex = uint32(len(f.X))
	}

	if _, err = fmt.Fprintf(ps, `%%!PS
	%% This is the color that the grid is drawn in.
/grid_major_color {1 .6 .6} def
/grid_color {.7 1 1} def
/line_color {.5 .5 .5} def
/dot_color {.1 .1 .1} def
/radius 1 def
/set_gray_by_index {
    MaxIdx MinIdx sub dup 0 ne {
        exch MinIdx sub exch div
        1.0 exch sub 0.85 mul
    } {
        pop pop 0.0
    } ifelse
    setgray
} bind def
%% The line width used for the grid.
/grid_major_lw 1.5 def
/grid_lw .5 def

%% Every major-th line is drawn in a different color and thickness.
/major 10 def

%% Usage: dx dy w h gridwh
%% Draw a grid over a supplied width and height
/gridwh {
  4 dict begin
    /h exch def
    /w exch def
    /dy exch def
    /dx exch def
    gsave
        %% Set line width and color
        grid_lw setlinewidth
        grid_color setrgbcolor
        %% draw
        newpath
        %% vertical lines
        dx dx w {
            0 moveto
            0 h rlineto
        } for
        %% horizontal lines
        dy dy h {
            0 exch moveto
            w 0 rlineto
        } for
        stroke
        newpath
        grid_major_lw setlinewidth
        grid_major_color setrgbcolor
        %% every 10th line
        0 dx major mul w {
            0 moveto
            0 h rlineto
        } for
        0 dy major mul h {
            0 exch moveto
            w 0 rlineto
        } for
        stroke
    grestore
  end
} bind def

%% Distance between dimension point and start of witness line
/dimoffs 6 def
%% Distance that the witness line descends past the dimension line.
/dimext 20 def
%% Font for dimensions
/dimfont /Helvetica def
%% Font size
/dimscale 12 def
%% dimension text offset
/dimtextoffs 12 def
%% Dimension color
/dimcol {1 .1 .1 setrgbcolor} def
%% This defines the length of the arrow-head.
/dimhead 30 def

%% Usage: x1 y1 x2 y2 arrow_head x3 y3
%% Sees a line from x1,y1 to x2,y2 and draws an arrow head on the latter.
%% Returns x3 y3, leaving it to the user to draw the line (x1,y1)--(x3,y3).
/_arrow_head {
    9 dict begin
        /y2 exch def /x2 exch def /y1 exch def /x1 exch def
        /dx x2 x1 sub def /dy y2 y1 sub def /ang dy dx atan def
        /len dx dup mul dy dup mul add sqrt def
        len 0 ne {
            /fact dimhead len 0.8 div div def
            gsave
                x2 y2 translate ang rotate
                newpath 0 0 moveto dimhead neg 4 {dup} repeat -.25 mul lineto
                .8 mul 0 lineto .25 mul lineto closepath fill
            grestore
            x2 dx fact mul sub y2 dy fact mul sub %% inside of the arrowhead
        } {
            x2 y2
        } ifelse
    end
} bind def

%% Usage: (text) _align_middle
/_align_middle {
	dimfont findfont dimscale scalefont setfont
	dimcol
    dup %% (text) (text)
    stringwidth pop %% (text) w
    -2 div 0 rmoveto
	show
} bind def

%% Draw a horizontal dimension
%% Usage x1 y1 x2 y2 offs (label) horizontal_dim
/horizontal_dim {
	gsave
	dimcol
    9 dict begin
        /label exch def
        /offs exch def
        /y2 exch def
        /x2 exch def
        /y1 exch def
        /x1 exch def
        /q y1 offs add def
        offs 0 ge {
            /v y1 dimoffs add def
            /w q dimext add def
        } {
            /v y1 dimoffs sub def
            /w q dimext sub def
        } ifelse
        %% Left witness line
        x1 v moveto x1 w lineto stroke
        %% Right witness line
        x2 v moveto x2 w lineto stroke
        %% arrow heads
        x2 q x1 q _arrow_head
        x1 q x2 q _arrow_head
        %% Dimension line
        moveto lineto stroke
        x1 x2 add 2 div q dimtextoffs add moveto label _align_middle
    end
	grestore
} bind def

%% Draw a vertical dimension
%% Usage x1 y1 x2 y2 offs (label) vertical_dim
/vertical_dim {
	gsave
	dimcol
    9 dict begin
        /label exch def
        /offs exch def
        /y2 exch def
        /x2 exch def
        /y1 exch def
        /x1 exch def
        /q x1 offs add def
        offs 0 ge {
            /v x1 dimoffs add def
            /w q dimext add def
        } {
            /v x1 dimoffs sub def
            /w q dimext sub def
        } ifelse
        %% Bottom witness line
        v y1 moveto w y1 lineto stroke
        %% Top witness line
        v y2 moveto w y2 lineto stroke
        %% arrow heads
        q y2 q y1 _arrow_head
        q y1 q y2 _arrow_head
        %% Dimension line
        moveto lineto stroke
        %% Rotated label
        q dimtextoffs sub y1 y2 add 2 div moveto
        gsave 90 rotate label _align_middle grestore
    end
	grestore
} bind def


`); err != nil {
		return err
	}

	xRange := 1.0
	if f.ixmax != f.ixmin {
		xRange = f.ixmax - f.ixmin
	}
	if _, err = fmt.Fprintf(ps, "/XValues [\n"); err != nil {
		return err
	}
	for i, x := range f.X {
		if _, err = fmt.Fprintf(ps, " %v\t%% %v\n", (x-f.ixmin)/xRange, i); err != nil {
			return err
		}
	}
	if _, err = fmt.Fprintf(ps, "] def\n"); err != nil {
		return err
	}

	if _, err = fmt.Fprintf(ps, "/YValues [\n"); err != nil {
		return err
	}
	for i, y := range f.Y {
		if _, err = fmt.Fprintf(ps, " %v\t%% %v", y, i); err != nil {
			return err
		}
		if i > 0 && i < len(f.X)-1 {
			yPrev := f.Y[i-1]
			yNext := f.Y[i+1]
			xPrev := f.X[i-1]
			xNext := f.X[i+1]
			xCurr := f.X[i]

			dy := yNext - yPrev
			dx1 := xCurr - xPrev
			dx2 := xNext - xPrev
			val := yPrev
			if dx2 != 0 {
				val = yPrev + dy*dx1/dx2
			}
			if _, err = fmt.Fprintf(ps, "\t%% interp: %v", val); err != nil {
				return err
			}
		}
		if _, err = fmt.Fprintf(ps, "\n"); err != nil {
			return err
		}
	}
	if _, err = fmt.Fprintf(ps, "] def\n"); err != nil {
		return err
	}

	if _, err = fmt.Fprintf(ps, "/ColorValues [\n"); err != nil {
		return err
	}
	for i := range f.X {
		var idx uint32
		if sequentialFallback {
			idx = uint32(i + 1)
		} else {
			idx = f.indices[i] - rawMin + 1
		}
		if _, err = fmt.Fprintf(ps, " %v\t%% %v\n", idx, i); err != nil {
			return err
		}
	}
	if _, err = fmt.Fprintf(ps, "] def\n"); err != nil {
		return err
	}

	if _, err = fmt.Fprintf(ps, "/MinIdx %v def\n/MaxIdx %v def\n/Xmin 0 def\n/Xmax 1 def\n/Ymin %v def\n/Ymax %v def\n",
		minIndex, maxIndex, f.iymin, f.iymax); err != nil {
		return err
	}

	if _, err = fmt.Fprintf(ps, `
/Xsize Xmax Xmin sub def
/Ysize Ymax Ymin sub def

/w currentpagedevice /PageSize get 0 get def
/h currentpagedevice /PageSize get 1 get def

w 10 div h 10 div w h gridwh

/Translate { %% x y Translate
	Ysize 0 ne {
		Ymin sub Ysize div h mul
	} {
		pop h 2 div
	} ifelse
	exch
	Xsize 0 ne {
		Xmin sub Xsize div w mul
	} {
		pop w 2 div
	} ifelse
	exch
} bind def

%% lines

1 1 XValues length 1 sub {  %% i    push integer i = 1 .. length(XValues)-1 on each iteration
newpath
ColorValues 1 index get set_gray_by_index
XValues                 %% i XVal
1 index 1 sub           %% i XVal i-1
get                     %% i x_{i-1}
YValues                 %% i x_{i-1} YVal
2 index 1 sub           %% i x_{i-1} YVal i-1
get                     %% i x_{i-1} y_{i-1}
Translate
moveto
XValues                 %% i XVal
1 index                 %% i XVal i
get                     %% i x_i
YValues                 %% i x_i YVal
2 index                 %% i x_i YVal i
get                     %% i x_i y_i
Translate
lineto
stroke
pop                     %% discard index variable
} for

%% dots

newpath
ColorValues 0 get set_gray_by_index
XValues 0 get YValues 0 get %% X[0] Y[0]
Translate
radius 0 360 arc           %% draw the first point
stroke
1 1 XValues length 1 sub {  %% i    push integer i = 1 .. length(XValues)-1 on each iteration
ColorValues 1 index get set_gray_by_index
XValues                 %% i XVal    push X array
1 index                 %% i XVal i  copy i from stack
get                     %% i x       get ith X value from array
YValues                 %% i x YVal
2 index                 %% i x YVal i  i is 1 position deeper now, so 2 index instead of 1
get                     %% i x y
Translate
radius 0 360 arc        %% i    draw the next point
stroke
pop                     %%      discard index variable
} for
`); err != nil {
		return err
	}

	if _, err = fmt.Fprintf(ps, "0 5 w 5 10 (%v - %v) horizontal_dim\n\t5 0 5 h 20 (%v - %v) vertical_dim\n\t\n\nshowpage\nquit\n",
		f.ixmin, f.ixmax, f.iymin, f.iymax); err != nil {
		return err
	}

	return nil
}

func (f *TabulatedFunction) canInsertPoint(x float64) bool {
	if math.IsNaN(x) {
		return false
	}
	if f.changed {
		f.update_spline()
	}
	if len(f.X) == 0 {
		return true
	}
	k, found := slices.BinarySearch(f.X, x)
	if found {
		return false
	}
	if k > 0 && x-f.X[k-1] < f.istep {
		return false
	}
	if k < len(f.X) && f.X[k]-x < f.istep {
		return false
	}
	return true
}
