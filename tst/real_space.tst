gap> RS_TEST_WRITE_FIXTURES := false;;
gap> ReadPackage("freefermionicSPT", "lib/real_space/tests/export_fixtures.g");
RS exact [ 0, "A" ]: [ 0 ] OK
RS exact [ 0, "D" ]: [ 2 ] OK
RS exact [ 0, "AI" ]: [ 0 ] OK
RS exact [ 0, "AII" ]: [ 0 ] OK
RS exact [ 1, "D" ]: [ 2 ] OK
RS exact [ 1, "AIII" ]: [ 0 ] OK
RS exact [ 1, "reflection" ]: [ 0 ] OK
RS exact [ 2, "A" ]: [ 0 ] OK
RS exact [ 2, "rotation" ]: [ 0, 0, 0, 0 ] OK
RS exact [ 0, "internal" ]: [ 0, 0 ] OK
RS exact [ 1, "internal" ]: [ 1, 1 ] OK
RS exact [ 2, "internal" ]: [ 0, 0 ] OK
RS exact [ 3, "internal" ]: [ 1, 1 ] OK
RS exact [ 4, "internal" ]: [ 0, 0 ] OK
RS exact backend tests passed
RS independent real module normalization passed
RS published S2 even/odd pairing examples passed
true
gap> Unbind(RS_TEST_WRITE_FIXTURES);
