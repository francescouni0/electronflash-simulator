// Provisional reconstruction from photographs. All dimensions in mm.
outer_width = 120;      // assumed: not unambiguously dimensioned
outer_depth = 120;      // 12 cm interpreted from drawing
outer_height = 210;     // 21 cm in drawing
wall = 5;               // estimated acrylic thickness
base_thickness = 8;     // estimated
shelf_height = 42;      // estimated height above underside
shelf_thickness = 5;    // estimated
hole_diameter = 20;    // estimated
$fn=96;
module enclosure() {
    color([0.7,0.9,1,0.35]) {
        cube([outer_width,outer_depth,base_thickness]);
        translate([0,0,base_thickness]) cube([outer_width,wall,outer_height-base_thickness]);
        translate([0,outer_depth-wall,base_thickness]) cube([outer_width,wall,outer_height-base_thickness]);
        translate([0,wall,base_thickness]) cube([wall,outer_depth-2*wall,outer_height-base_thickness]);
        translate([outer_width-wall,wall,base_thickness]) cube([wall,outer_depth-2*wall,outer_height-base_thickness]);
        difference() {
            translate([wall,wall,shelf_height-shelf_thickness/2])
                cube([outer_width-2*wall,outer_depth-2*wall,shelf_thickness]);
            translate([outer_width/2,outer_depth/2,shelf_height-shelf_thickness])
                cylinder(h=2*shelf_thickness,d=hole_diameter);
        }
    }
}
enclosure();
