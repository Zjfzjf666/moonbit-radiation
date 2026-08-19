// Boundary and geometry tests for layered shields and finite apertures.

///|
test "layer stack preserves order and coordinates" {
  let layers = lead_concrete_wall(2.0, 5.0)
  let stack = LayerStack::from_layers(layers)
  assert_true(stack.length() == 2)
  assert_close(stack.thickness(), 7.0, 1.0e-12)
  match stack.locate(-0.01) {
    LayerLocation::OutsideBefore => ()
    _ => fail("negative z must be outside before")
  }
  match stack.locate(0.0) {
    LayerLocation::Inside(index=0, depth~) => assert_close(depth, 0.0, 1.0e-12)
    _ => fail("front boundary must enter first layer")
  }
  match stack.locate(1.5) {
    LayerLocation::Inside(index=0, depth~) => assert_close(depth, 1.5, 1.0e-12)
    _ => fail("interior point must be in first layer")
  }
  match stack.locate(2.0) {
    LayerLocation::Inside(index=1, depth~) => assert_close(depth, 0.0, 1.0e-12)
    _ => fail("shared boundary must enter second layer")
  }
  match stack.locate(6.999999) {
    LayerLocation::Inside(index=1, depth~) => assert_true(depth > 4.9)
    _ => fail("last interior point must be in second layer")
  }
  match stack.locate(7.0) {
    LayerLocation::OutsideAfter => ()
    _ => fail("end boundary must be outside after")
  }
}

///|
test "layer stack handles zero thickness regions" {
  let layers = [
    ShieldingLayer::new(Material::lead(), 0.0),
    ShieldingLayer::new(Material::iron(), 1.0),
  ]
  let stack = LayerStack::from_layers(layers)
  assert_close(stack.thickness(), 1.0, 1.0e-12)
  match stack.material_at(0.1) {
    Some((material, index)) => {
      assert_true(index == 1)
      assert_true(material.name == "Iron")
    }
    None => fail("positive thickness layer must be discoverable")
  }
}

///|
test "next boundary points in both directions" {
  let stack = LayerStack::from_layers(lead_concrete_wall(2.0, 5.0))
  let forward = stack.next_boundary(
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(0.0, 0.0, 1.0),
  )
  match forward {
    Some(hit) => {
      assert_close(hit.distance, 1.0, 1.0e-12)
      assert_close(hit.boundary_z, 2.0, 1.0e-12)
      assert_true(hit.direction == 1)
    }
    None => fail("forward boundary must exist")
  }
  let backward = stack.next_boundary(
    Vector3::new(0.0, 0.0, 3.0),
    Vector3::new(0.0, 0.0, -1.0),
  )
  match backward {
    Some(hit) => {
      assert_close(hit.distance, 1.0, 1.0e-12)
      assert_close(hit.boundary_z, 2.0, 1.0e-12)
      assert_true(hit.direction == -1)
    }
    None => fail("backward boundary must exist")
  }
  assert_true(
    stack.next_boundary(Vector3::zero(), Vector3::new(1.0, 0.0, 0.0)) is None,
  )
}

///|
test "vector algebra remains normalized" {
  let first = Vector3::new(1.0, 2.0, 3.0)
  let second = Vector3::new(-2.0, 4.0, 1.0)
  assert_close(first.length_squared(), 14.0, 1.0e-12)
  assert_close(first.subtract(second).x, 3.0, 1.0e-12)
  assert_close(first.cross(second).dot(first), 0.0, 1.0e-10)
  assert_close(first.normalize().length(), 1.0, 1.0e-12)
  assert_close(Vector3::zero().normalize().z, 1.0, 1.0e-12)
  assert_close(first.lerp(second, 0.5).x, -0.5, 1.0e-12)
  assert_close(
    Vector3::new(3.0, 0.0, 0.0).reflect(Vector3::new(1.0, 0.0, 0.0)).x,
    -3.0 / 3.0,
    1.0e-12,
  )
}

///|
test "aperture and box boundaries" {
  let aperture = RectangularAperture::new(
    2.0,
    1.0,
    Vector3::new(0.0, 0.0, 3.0),
    Vector3::new(0.0, 0.0, 1.0),
  )
  assert_close(aperture.area(), 8.0, 1.0e-12)
  assert_true(aperture.contains(Vector3::new(2.0, 1.0, 3.0)))
  assert_true(!aperture.contains(Vector3::new(2.1, 0.0, 3.0)))
  match aperture.plane_distance(Vector3::zero(), Vector3::new(0.0, 0.0, 1.0)) {
    Some(value) => assert_close(value, 3.0, 1.0e-12)
    None => fail("ray should intersect aperture plane")
  }
  let interval = ray_box_interval(
    Vector3::new(0.0, 0.0, -5.0),
    Vector3::new(0.0, 0.0, 1.0),
    Vector3::new(-1.0, -1.0, -1.0),
    Vector3::new(1.0, 1.0, 1.0),
  )
  assert_true(interval.intersects)
  assert_close(interval.entry, 4.0, 1.0e-12)
  assert_close(interval.exit, 6.0, 1.0e-12)
  let cylinder = CylinderGeometry::new(
    1.0,
    4.0,
    Vector3::zero(),
    Vector3::new(0.0, 0.0, 1.0),
  )
  assert_close(cylinder.volume(), 12.566370614359172, 1.0e-10)
  let cylinder_hit = cylinder.ray_interval(
    Vector3::new(-2.0, 0.0, 0.0),
    Vector3::new(1.0, 0.0, 0.0),
  )
  assert_true(cylinder_hit.intersects)
  assert_close(cylinder_hit.entry, 1.0, 1.0e-12)
  assert_close(cylinder_hit.exit, 3.0, 1.0e-12)
}

///|
test "geometry presets retain material properties" {
  let walls = [
    lead_concrete_wall(1.0, 2.0),
    iron_concrete_wall(1.0, 2.0),
    water_phantom(3.0),
    air_lead_collimator(5.0, 0.5),
  ]
  let energy = 0.662
  let mut i = 0
  while i < walls.length() {
    let stack = LayerStack::from_layers(walls[i])
    assert_true(stack.thickness() > 0.0)
    assert_true(stack.optical_depth(energy) >= 0.0)
    i = i + 1
  }
  assert_true(areal_density(lead_concrete_wall(1.0, 2.0)) > 0.0)
  assert_true(strongest_material(1.0).density > 0.0)
}

///|
test "mesh deposits conserve segment energy" {
  let mesh = Mesh1D::new(0.0, 10.0, 10)
  mesh.deposit_segment(-1.0, 11.0, 12.0)
  assert_close(mesh.total_score(), 10.0, 1.0e-12)
  assert_true(mesh.cells() == 10)
  assert_close(mesh.score_at(0), 1.0, 1.0e-12)
  assert_close(mesh.score_at(9), 1.0, 1.0e-12)
  let profile = mesh.profile()
  assert_true(profile.length() == 10)
  assert_close(profile[0].0, 0.5, 1.0e-12)
}

///|
test "two dimensional mesh handles edges" {
  let mesh = Mesh2D::new(-1.0, 1.0, -1.0, 1.0, 4, 4)
  mesh.deposit(0.0, 0.0, 5.0)
  mesh.deposit(-1.0, -1.0, 3.0)
  mesh.deposit(2.0, 0.0, 100.0)
  assert_close(mesh.total_score(), 8.0, 1.0e-12)
  assert_true(mesh.index_at(2.0, 0.0) is None)
  assert_true(mesh.maximum().1 == 5.0)
}
