// Spatial scoring meshes for dose and energy-deposition diagnostics.

///|
/// Creates a one-dimensional uniform scoring mesh.
pub fn Mesh1D::new(start : Double, end : Double, cells : Int) -> Mesh1D {
  let count = if cells <= 0 { 1 } else { cells }
  let lo = if end > start { start } else { 0.0 }
  let hi = if end > start { end } else { 1.0 }
  {
    start: lo,
    end: hi,
    cell_width: (hi - lo) / count.to_double(),
    scores: Array::make(count, 0.0),
    counts: Array::make(count, 0),
  }
}

///|
/// Returns the mesh cell count.
pub fn Mesh1D::cells(self : Mesh1D) -> Int {
  self.scores.length()
}

///|
/// Maps a z coordinate to a mesh cell.
pub fn Mesh1D::index_at(self : Mesh1D, z : Double) -> Int? {
  if z < self.start || z >= self.end {
    None
  } else {
    let raw = ((z - self.start) / self.cell_width).floor().to_int()
    if raw < 0 || raw >= self.scores.length() {
      None
    } else {
      Some(raw)
    }
  }
}

///|
/// Adds one point score to the corresponding cell.
pub fn Mesh1D::deposit(self : Mesh1D, z : Double, energy : Double) -> Unit {
  match self.index_at(z) {
    Some(index) => {
      self.scores[index] = self.scores[index] + energy
      self.counts[index] = self.counts[index] + 1
    }
    None => ()
  }
}

///|
/// Scores a continuous energy deposition uniformly along a segment.
pub fn Mesh1D::deposit_segment(
  self : Mesh1D,
  start_z : Double,
  end_z : Double,
  energy : Double,
) -> Unit {
  if energy == 0.0 || start_z == end_z {
    self.deposit((start_z + end_z) * 0.5, energy)
    return
  }
  let low = if start_z < end_z { start_z } else { end_z }
  let high = if start_z < end_z { end_z } else { start_z }
  let path = high - low
  let clipped_low = if low < self.start { self.start } else { low }
  let clipped_high = if high > self.end { self.end } else { high }
  if clipped_high <= clipped_low {
    return
  }
  let first = ((clipped_low - self.start) / self.cell_width).floor().to_int()
  let last = ((clipped_high - self.start) / self.cell_width).floor().to_int()
  let mut index = if first < 0 { 0 } else { first }
  let end_index = if last >= self.scores.length() {
    self.scores.length() - 1
  } else {
    last
  }
  while index <= end_index {
    let cell_low = self.start + index.to_double() * self.cell_width
    let cell_high = cell_low + self.cell_width
    let overlap_low = if clipped_low > cell_low {
      clipped_low
    } else {
      cell_low
    }
    let overlap_high = if clipped_high < cell_high {
      clipped_high
    } else {
      cell_high
    }
    if overlap_high > overlap_low {
      let share = energy * (overlap_high - overlap_low) / path
      self.scores[index] = self.scores[index] + share
      self.counts[index] = self.counts[index] + 1
    }
    index = index + 1
  }
}

///|
/// Returns a cell score by index.
pub fn Mesh1D::score_at(self : Mesh1D, index : Int) -> Double {
  match self.scores.get(index) {
    Some(value) => value
    None => 0.0
  }
}

///|
/// Returns the total scored energy.
pub fn Mesh1D::total_score(self : Mesh1D) -> Double {
  let mut total = 0.0
  let mut i = 0
  while i < self.scores.length() {
    total = total + self.scores[i]
    i = i + 1
  }
  total
}

///|
/// Returns the largest cell score and index.
pub fn Mesh1D::maximum(self : Mesh1D) -> (Int, Double) {
  let mut index = -1
  let mut value = 0.0
  let mut i = 0
  while i < self.scores.length() {
    if self.scores[i] > value {
      index = i
      value = self.scores[i]
    }
    i = i + 1
  }
  (index, value)
}

///|
/// Returns cell center coordinates and scores.
pub fn Mesh1D::profile(self : Mesh1D) -> Array[(Double, Double)] {
  let result = []
  let mut i = 0
  while i < self.scores.length() {
    result.push(
      (self.start + (i.to_double() + 0.5) * self.cell_width, self.scores[i]),
    )
    i = i + 1
  }
  result
}

///|
/// Creates a two-dimensional uniform mesh.
pub fn Mesh2D::new(
  min_x : Double,
  max_x : Double,
  min_y : Double,
  max_y : Double,
  cells_x : Int,
  cells_y : Int,
) -> Mesh2D {
  let nx = if cells_x <= 0 { 1 } else { cells_x }
  let ny = if cells_y <= 0 { 1 } else { cells_y }
  let lo_x = if max_x > min_x { min_x } else { 0.0 }
  let hi_x = if max_x > min_x { max_x } else { 1.0 }
  let lo_y = if max_y > min_y { min_y } else { 0.0 }
  let hi_y = if max_y > min_y { max_y } else { 1.0 }
  {
    min_x: lo_x,
    max_x: hi_x,
    min_y: lo_y,
    max_y: hi_y,
    cells_x: nx,
    cells_y: ny,
    scores: Array::make(nx * ny, 0.0),
    counts: Array::make(nx * ny, 0),
  }
}

///|
/// Maps a point to the flattened row-major mesh index.
pub fn Mesh2D::index_at(self : Mesh2D, x : Double, y : Double) -> Int? {
  if x < self.min_x || x >= self.max_x || y < self.min_y || y >= self.max_y {
    return None
  }
  let width = (self.max_x - self.min_x) / self.cells_x.to_double()
  let height = (self.max_y - self.min_y) / self.cells_y.to_double()
  let ix = ((x - self.min_x) / width).floor().to_int()
  let iy = ((y - self.min_y) / height).floor().to_int()
  if ix < 0 || ix >= self.cells_x || iy < 0 || iy >= self.cells_y {
    None
  } else {
    Some(iy * self.cells_x + ix)
  }
}

///|
/// Deposits an energy score at a transverse point.
pub fn Mesh2D::deposit(
  self : Mesh2D,
  x : Double,
  y : Double,
  energy : Double,
) -> Unit {
  match self.index_at(x, y) {
    Some(index) => {
      self.scores[index] = self.scores[index] + energy
      self.counts[index] = self.counts[index] + 1
    }
    None => ()
  }
}

///|
/// Returns the score at a flattened index.
pub fn Mesh2D::score_at(self : Mesh2D, index : Int) -> Double {
  match self.scores.get(index) {
    Some(value) => value
    None => 0.0
  }
}

///|
/// Returns the sum of all two-dimensional scores.
pub fn Mesh2D::total_score(self : Mesh2D) -> Double {
  let mut total = 0.0
  let mut i = 0
  while i < self.scores.length() {
    total = total + self.scores[i]
    i = i + 1
  }
  total
}

///|
/// Returns the location and value of the largest 2D score.
pub fn Mesh2D::maximum(self : Mesh2D) -> (Int, Double) {
  let mut index = -1
  let mut value = 0.0
  let mut i = 0
  while i < self.scores.length() {
    if self.scores[i] > value {
      index = i
      value = self.scores[i]
    }
    i = i + 1
  }
  (index, value)
}

///|
/// Normalizes a mesh by the number of histories.
pub fn normalize_mesh_scores(mesh : Mesh1D, histories : Int) -> Array[Double] {
  let result = Array::make(mesh.scores.length(), 0.0)
  if histories <= 0 {
    return result
  }
  let denominator = histories.to_double()
  let mut i = 0
  while i < result.length() {
    result[i] = mesh.scores[i] / denominator
    i = i + 1
  }
  result
}
