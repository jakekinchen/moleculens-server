package main

import (
	"reflect"
	"testing"
)

func TestParseOriginsTrimsWhitespace(t *testing.T) {
	got := parseOrigins(" https://a.example , ,http://localhost:3000 ")
	want := []string{"https://a.example", "http://localhost:3000"}
	if !reflect.DeepEqual(got, want) {
		t.Fatalf("got %v, want %v", got, want)
	}
}

func TestDefaultDBMaxConnsFitsSmallHostBudget(t *testing.T) {
	// compose.vps1.yml sets max_connections=32 (29 usable after 3 superuser slots).
	// Total steady-state + daily gc + pg_dump + pg_isready must stay safely below 29.
	total := defaultDBMaxConns("api") + 2*defaultDBMaxConns("worker") + defaultDBMaxConns("gc") + 3
	if total > 29 {
		t.Fatalf("default connection budget %d exceeds VPS max usable connections (29)", total)
	}
}
